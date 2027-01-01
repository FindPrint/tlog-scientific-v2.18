"""Independent C2 reanalysis of the bundled survival snapshots. No network calls."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.special import softmax


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT / "data" / "biomed_evidence"
INH, MTAP, KRAS, CDKN = "inhba_z", "mtap_homdel", "kras_mut", "cdkn2a_homdel"
PAAD, EXT = "PAAD_PDAC", "CPTAC3_PDAC_EXT"
CONFIG = {
    PAAD: ("tcga_paad_pdac_survival.csv", [INH, MTAP, KRAS, "age"]),
    "GBM": ("tcga_gbm_survival.csv", [INH, MTAP, "age"]),
    "MESO": ("tcga_meso_survival.csv", [INH, MTAP, "age"]),
    "BLCA": ("tcga_blca_survival.csv", [INH, MTAP, KRAS, "age"]),
    EXT: ("cptac_2021_pdac_external_survival.csv", [INH, "age"]),
}
GROUPS = {
    "MTAP_homdel_vs_WT": "group_mtap",
    "INHBA_high_vs_low": "group_inhba",
    "MTAP_del_AND_INHBA_high_vs_Other": "group_highrisk_combo",
}
Z95 = stats.norm.ppf(0.975)
N_BOOT, SEED = 5000, 20261231


def load_data() -> dict[str, pd.DataFrame]:
    frames = {}
    for cohort, (filename, cols) in CONFIG.items():
        d = pd.read_csv(DATA / filename)
        if not (d.patient_id.is_unique and d.sample_id.is_unique and not d.isna().any().any()
                and d.os_event.isin([0, 1]).all() and (d.os_months > 0).all()
                and np.isfinite(d[cols + ["os_months"]]).all().all()):
            raise ValueError(f"Invalid input or missing values in {filename}")
        if cohort != EXT:
            # stroma_score itself includes INHBA. Construct a separate two-gene proxy.
            np.testing.assert_allclose(d.stroma_score, d[[INH, "col1a1_z", "postn_z"]].mean(axis=1),
                                       atol=0.00005)
            d["proxy"] = d[["col1a1_z", "postn_z"]].mean(axis=1)
        frames[cohort] = d
    return frames


@dataclass
class Fit:
    terms: list[str]
    means: np.ndarray
    beta: np.ndarray
    se: np.ndarray
    ph_term_p: np.ndarray
    ph_global_p: float
    death_times: np.ndarray
    baseline_increment: np.ndarray

    def linear(self, other):
        return (other[self.terms].to_numpy() - self.means) @ self.beta

    def survival(self, other, horizon):
        h = self.baseline_increment[self.death_times <= horizon].sum()
        return np.exp(-h * np.exp(self.linear(other)))


def cox(d: pd.DataFrame, terms: list[str]) -> Fit:
    """Efron's partial score using explicit risk-set rows, solved by scipy.hybr."""
    t, e = d.os_months.to_numpy(), d.os_event.to_numpy().astype(bool)
    x = d[terms].to_numpy(dtype=float, copy=True)
    means = x.mean(axis=0)
    x -= means
    failures = np.flatnonzero(e)
    failures = failures[np.argsort(t[failures], kind="stable")]
    times = t[failures]
    _, first, groups, counts = np.unique(times, return_index=True, return_inverse=True,
                                          return_counts=True)
    fraction = (np.arange(len(times)) - first[groups]) / counts[groups]
    risk = t[None, :] >= times[:, None]
    tied = (t[None, :] == times[:, None]) & e[None, :]
    with np.errstate(divide="ignore"):
        log_risk = np.log(risk.astype(float) - fraction[:, None] * tied)
    xx = np.einsum("ni,nj->nij", x, x).reshape(len(x), -1)

    def moments(beta):
        w = softmax(log_risk + x @ beta, axis=1)
        mu = w @ x
        second = (w @ xx).reshape(-1, len(terms), len(terms))
        return x[failures] - mu, second - np.einsum("ni,nj->nij", mu, mu)

    solution = optimize.root(lambda b: moments(b)[0].sum(axis=0), np.zeros(len(terms)),
                             jac=lambda b: -moments(b)[1].sum(axis=0), method="hybr",
                             options={"xtol": 1e-10})
    if not solution.success or np.max(np.abs(solution.fun)) > 1e-6:
        raise ArithmeticError(f"Cox fit failed {terms} {solution.message}")
    beta = solution.x
    residuals, info = moments(beta)
    variance = np.linalg.inv(info.sum(axis=0))
    # Score test for time-varying coefficients. Partial out the main effects.
    logtime = np.log(times)
    logtime -= logtime.mean()
    score = residuals.T @ logtime
    cross = np.einsum("t,tij->ij", logtime, info)
    adjusted = np.einsum("t,tij->ij", logtime**2, info) - cross @ variance @ cross.T
    individual = stats.chi2.sf(score**2 / np.diag(adjusted), 1)
    global_p = stats.chi2.sf(score @ np.linalg.solve(adjusted, score), len(terms))
    # One increment per death also for ties, with the common Breslow denominator.
    increments = 1 / (risk @ np.exp(x @ beta))
    return Fit(terms, means, beta, np.sqrt(variance.diagonal()), individual, global_p,
               times, increments)


def estimate(b, se):
    return dict(beta=b, se=se, hr=np.exp(b), lo95=np.exp(b - Z95 * se),
                hi95=np.exp(b + Z95 * se), p=2 * stats.norm.sf(abs(b / se)))


def logrank(d, name):
    t, e = d.os_months.to_numpy(), d.os_event.to_numpy()
    if d[name].nunique() != 2:
        raise ValueError("A two-group log-rank test requires two distinct groups")
    arm = (d[name] == d[name].iloc[0]).to_numpy()
    u = np.unique(t[e == 1])[:, None]
    at_risk = t >= u
    expected_share = at_risk[:, arm].sum(axis=1) / at_risk.sum(axis=1)
    deaths = ((t == u) & (e == 1)).sum(axis=1)
    n = at_risk.sum(axis=1)
    var = (deaths * expected_share * (1 - expected_share) * (n - deaths) /
           np.maximum(n - 1, 1)).sum()
    chi2 = (e[arm].sum() - expected_share @ deaths)**2 / var
    return dict(chi2=chi2, p=stats.chi2.sf(chi2, 1))


def bh(p):
    """Benjamini-Hochberg adjusted p values on the unrounded input."""
    p = np.array(p, dtype=float)
    order = np.argsort(p)
    raw = p[order] * len(p) / np.arange(1, len(p) + 1)
    result = np.empty_like(p)
    result[order] = np.minimum.accumulate(raw[::-1])[::-1].clip(max=1)
    return result


def analyse(frames):
    rows, lr, diagnostics = [], [], []
    for cohort, d in frames.items():
        base = CONFIG[cohort][1]
        variants = {"C2": base, "common_age": [INH, "age"]}
        diag = dict(cohort=cohort, n=len(d), deaths=d.os_event.sum(), kras_mut=d.kras_mut.sum(),
                    kras_nonmut_deaths=d.loc[d.kras_mut == 0, "os_event"].sum(),
                    inhba_mean=d[INH].mean(), inhba_sd=d[INH].std())
        if cohort in (PAAD, EXT):
            variants["common_age_kras"] = [INH, "age", KRAS]
        if cohort != EXT:
            diag.update(mtap_del=d[MTAP].sum(), cdkn_del=d[CDKN].sum(),
                        both_del=(d[MTAP] * d[CDKN]).sum(), r_proxy_inhba=d["proxy"].corr(d[INH]))
            variants["C2_plus_proxy"] = base + ["proxy"]
            variants["C2_plus_cdkn2a"] = base + [CDKN]
        diagnostics.append(diag)
        for strat, col in GROUPS.items():
            if col in d:
                lr.append(dict(cohort=cohort, stratification=strat, **logrank(d, col)))
        for variant, terms in variants.items():
            fit = cox(d, terms)
            for i, term in enumerate(terms):
                rows.append(dict(cohort=cohort, model=variant, terms="+".join(terms),
                                 term=term, **estimate(fit.beta[i], fit.se[i]),
                                 ph_logtime_p=fit.ph_term_p[i], ph_logtime_global_p=fit.ph_global_p))
    coef, log = pd.DataFrame(rows), pd.DataFrame(lr)
    tcga = coef.cohort.ne(EXT) & coef.model.eq("C2")
    for term in [INH, MTAP]:
        mask = tcga & coef.term.eq(term)
        coef.loc[mask, "q_tcga_per_marker4"] = bh(coef.loc[mask, "p"])
    two = tcga & coef.term.isin([INH, MTAP])
    coef.loc[two, "q_tcga_two_markers8"] = bh(coef.loc[two, "p"])
    log_tcga = log.cohort.ne(EXT)
    log.loc[log_tcga, "q_tcga_logrank12"] = bh(log.loc[log_tcga, "p"])
    q = bh(np.r_[coef.loc[tcga, "p"], log.loc[log_tcga, "p"]])
    if len(q) != 26:
        raise ValueError("Unexpected test family")
    coef.loc[tcga, "q_tcga_26"] = q[:tcga.sum()]
    log.loc[log_tcga, "q_tcga_26"] = q[tcga.sum():]
    return coef, log, pd.DataFrame(diagnostics)


def meta(coef):
    rows = []
    for label in ["C2", "common_age", "common_age_kras"]:
        x = coef.loc[(coef.model == label) & (coef.term == INH) &
                     coef.cohort.isin([PAAD, EXT])]
        if len(x) != 2:
            raise ValueError("Two cohorts required")
        w = 1 / x.se**2
        b = np.average(x.beta, weights=w)
        q = (w * (x.beta - b)**2).sum()
        rows.append(dict(model=label, **estimate(b, np.sqrt(1 / w.sum())), cochran_Q=q,
                         heterogeneity_p=stats.chi2.sf(q, 1)))
    return pd.DataFrame(rows)


def time_split(frames, cutoff=12.0):
    """Exploratory follow-up split. Risk sets after cutoff include only survivors under follow-up."""
    rows = []
    for cohort in (PAAD, EXT):
        full = frames[cohort]
        for interval in ("early", "late"):
            if interval == "early":
                subset = full.copy()
                subset.loc[subset.os_months > cutoff, "os_event"] = 0
                subset["os_months"] = subset.os_months.clip(upper=cutoff)
            else:
                subset = full.loc[full.os_months > cutoff].copy()
                subset["os_months"] -= cutoff
            for label, terms in {"C2": CONFIG[cohort][1], "common_age": [INH, "age"]}.items():
                fit = cox(subset, terms)
                rows.append(dict(cohort=cohort, interval=interval, cutoff_months=cutoff, model=label,
                                 n=len(subset), deaths=subset.os_event.sum(),
                                 **estimate(fit.beta[0], fit.se[0])))
    return pd.DataFrame(rows)


def km(t, e, weights, horizon):
    """Weighted KM through horizon. Return survival and survival immediately before each t."""
    grid = np.unique(t[(e == 1) & (t <= horizon)])
    at_risk = weights @ (t[:, None] >= grid)
    failures = weights @ ((t[:, None] == grid) & (e[:, None] == 1))
    frac = np.divide(failures, at_risk, out=np.zeros_like(failures), where=at_risk > 0)
    curve = np.column_stack((np.ones(len(weights)), np.cumprod(1 - frac, axis=1)))
    return curve[:, -1], curve[:, np.searchsorted(grid, t, side="left")]


def harrell(t, e, weights, linear):
    pairs = (e[:, None] == 1) & (t[None, :] > t[:, None])
    credit = (linear[:, None] > linear[None, :]) + 0.5 * (linear[:, None] == linear[None, :])
    num = ((weights @ (pairs * credit)) * weights).sum(axis=1)
    denom = ((weights @ pairs) * weights).sum(axis=1)
    return num / denom


def brier(t, e, weights, pred, horizon):
    """IPCW Brier score with the censoring KM estimated anew in each evaluation sample."""
    g, g_before = km(t, 1 - e, weights, horizon)
    if np.min(g) <= 0:
        raise ValueError("No censoring support at horizon")
    error_death = ((t <= horizon) & (e == 1)) * pred**2
    error_alive = (t > horizon) * (1 - pred)**2
    loss = error_death / g_before + error_alive / g[:, None]
    return (weights * loss).sum(axis=1) / weights.sum(axis=1)


def freeze_and_transfer(frames):
    train, test = frames[PAAD], frames[EXT]
    t, e = test.os_months.to_numpy(), test.os_event.to_numpy()
    # Row zero denotes the original sample. Bootstrap paired test patients, never pairs.
    rng = np.random.default_rng(SEED)
    w = np.vstack((np.ones(len(t)), rng.multinomial(len(t), np.full(len(t), 1 / len(t)),
                                                    size=N_BOOT)))
    results, calibration = [], []

    def append(model, metric, values, horizon=None):
        if not np.isfinite(values).all():
            raise ValueError(f"Undefined value for {model}/{metric}")
        lo, hi = np.quantile(values[1:], [0.025, 0.975])
        results.append(dict(model=model, metric=metric, months=horizon, estimate=values[0],
                            lo95=lo, hi95=hi, n_boot=N_BOOT))

    horizons = [12.0, 18.0]
    for h in horizons:
        observed, _ = km(t, e, w, h)
        append("external_KM", "survival", observed, h)
        # Include a reference prediction using only TCGA training-time survival.
        s_train = km(train.os_months.to_numpy(), train.os_event.to_numpy(),
                     np.ones((1, len(train))), h)[0][0]
        append("training_KM", "brier", brier(t, e, w, np.full(len(t), s_train), h), h)
    for base in [["age"], ["age", KRAS]]:
        label = "+".join(base)
        simple, augmented = cox(train, base), cox(train, base + [INH])
        c0 = harrell(t, e, w, simple.linear(test))
        c1 = harrell(t, e, w, augmented.linear(test))
        append(label, "harrell_c", c0)
        append(label + "+inhba_z", "harrell_c", c1)
        append(label, "delta_c_adding_inhba", c1 - c0)
        for fit in [simple, augmented]:
            lp = fit.linear(test)
            diagnostic = cox(test.assign(lp=lp), ["lp"])
            b, se = diagnostic.beta[0], diagnostic.se[0]
            calibration.append(dict(model="+".join(fit.terms), slope=b, lo95=b-Z95*se, hi95=b+Z95*se,
                                    **{f"coef_{term}": v for term, v in zip(fit.terms, fit.beta)}))
        for h in horizons:
            s0, s1 = simple.survival(test, h), augmented.survival(test, h)
            b0, b1 = brier(t, e, w, s0, h), brier(t, e, w, s1, h)
            append(label, "brier", b0, h)
            append(label + "+inhba_z", "brier", b1, h)
            append(label, "delta_brier_adding_inhba", b1 - b0, h)
            append(label, "mean_pred_survival", w @ s0 / len(t), h)
            append(label + "+inhba_z", "mean_pred_survival", w @ s1 / len(t), h)
    return pd.DataFrame(results), pd.DataFrame(calibration)


def check_reference(coef, log):
    # Archived results are used for checks only, after the statistical calculations.
    ref = pd.read_csv(ROOT / "results" / "voletC2_monolithe_survie_4cancers_tcga.csv")
    checked = []
    for _, row in ref.iterrows():
        x = coef.loc[(coef.model == "C2") & (coef.cohort == row.cohort)].set_index("term")
        lr = log.loc[(log.cohort == row.cohort) & (log.stratification == row.stratification)].iloc[0]
        tests = {"logrank_p_asymp": (lr.p, 5), "logrank_chi2": (lr.chi2, 4),
                 "cox_beta_inhba_z": (x.loc[INH, "beta"], 6), "cox_se_inhba_z": (x.loc[INH, "se"], 6)}
        for term in x.index:
            tests["cox_hr_" + term] = (x.loc[term, "hr"], 4)
            tests["cox_p_" + term] = (x.loc[term, "p"], 5)
        for key, (value, digits) in tests.items():
            if abs(value - row[key]) > 0.50001 * 10**-digits:
                raise AssertionError((row.cohort, key, value, row[key]))
            checked.append(key)
    if len(ref) != 13:
        raise ValueError("Expected 13 archived C2 rows")
    print(f"Verified {len(checked)} rounded fields on 13 C2 rows, including repeated estimates.")


def write(df, filename):
    df.to_csv(OUT / filename, index=False, float_format="%.10g", lineterminator="\n")


def main():
    frames = load_data()
    coef, lr, diagnostics = analyse(frames)
    pooled = meta(coef)
    split = time_split(frames)
    transfer, slopes = freeze_and_transfer(frames)
    check_reference(coef, lr)
    write(diagnostics, "cohorts.csv")
    write(coef, "cox.csv")
    write(lr, "logrank.csv")
    write(pooled, "meta.csv")
    write(split, "time_split.csv")
    write(transfer, "transfer.csv")
    write(slopes, "transfer_slopes.csv")
    print(coef.loc[coef.term.isin([INH, MTAP])].drop(columns="terms").to_string(index=False))
    print(pooled.to_string(index=False))
    print(transfer.to_string(index=False))


if __name__ == "__main__":
    main()
