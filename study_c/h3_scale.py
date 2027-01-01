"""H3 r11. Constrained identification on synthetic data, no clinical inputs."""
from __future__ import annotations

import numpy as np
from scipy.optimize import LinearConstraint, least_squares, minimize
from scipy.special import exprel

SEED = 20270101
ELL = np.log([2.0, 4.0])
BOUNDS = ([0.001, 1.0, 0.0001], [5.0, 2.5, 20.0])
STARTS = ((0.4, 1.3, 0.6), (1.0, 2.0, 1.5), (1.8, 2.4, 3.0))


def to_ab(theta):
    s, r, a = theta
    return np.array([s * r, s, a])


def to_sr(theta):
    alpha, beta, a = theta
    if beta <= 0:
        raise ValueError("R is undefined at beta=0")
    return np.array([beta, alpha / beta, a])


def admissible_ab(theta, tol=0.0):
    alpha, beta, a = theta
    return (0.001 - tol <= beta <= 5 + tol and beta - tol <= alpha <= 2.5 * beta + tol
            and 0.0001 - tol <= a <= 20 + tol)


def generate(x, k, a):
    """Forward solution for the generator. The fitter uses the reciprocal equation."""
    z = np.asarray(k)[..., None] * ELL
    x = np.asarray(x)[..., None]
    return x * np.exp(z) / (1.0 + a * x * ELL * exprel(z))


def flow(theta, d, x, mode="sr", *, derivative=False):
    """Outputs at scales 32, 64 and optionally their analytic parameter Jacobian."""
    d, x = np.asarray(d, dtype=float), np.asarray(x, dtype=float)
    if mode == "sr":
        s, r, a = theta
        k, dk = s * (r - d), (r - d, np.full_like(d, s))
    elif mode == "ab":
        alpha, beta, a = theta
        k, dk = alpha - beta * d, (np.ones_like(d), -d)
    elif mode == "no_D":
        alpha, a = theta
        k, dk = np.full_like(d, alpha), (np.ones_like(d),)
    elif mode == "profile":
        # theta is (s, a). The independent variable here is R - D.
        s, a = theta
        k, dk = s * d, (d,)
    else:
        raise ValueError(mode)
    z = -k[:, None] * ELL
    exponent = np.exp(z)
    b = ELL * exprel(z)
    u = 1.0 / (exponent / x[:, None] + a * b)
    if not derivative:
        return u
    # dB/dk for B = integral_0^ell exp(-k v) dv. Avoid cancellation at zero.
    small = np.abs(z) < 1e-4
    db = (ELL * exponent - b) / np.where(small, 1.0, k[:, None])
    db[small] = (-ELL**2 * (0.5 + z / 3 + z**2 / 8 + z**3 / 30))[small]
    du = u**2 * (ELL * exponent / x[:, None] - a * db)
    columns = [du * col[:, None] for col in dk] + [-u**2 * b]
    return u, np.stack(columns, axis=-1).reshape(u.size, len(theta))


def fit(d, x, y, mode="sr", r=None):
    """Three fixed starts. A failed start is logged. No valid solution stops the run."""
    if mode == "profile":
        d = r - d
        bounds = [[v[0], v[2]] for v in BOUNDS]
        starts = [(s, a) for s, _, a in STARTS]
    elif mode == "no_D":
        bounds = ([-5.0, 0.0001], [7.5, 20.0])
        starts = [(-0.3, 0.6), (0.3, 1.5), (1.0, 3.0)]
    elif mode == "ab":
        # Equality of feasible sets requires *both* inequalities, even near beta=0.
        starts = [to_ab(v) for v in STARTS]
        region = LinearConstraint([[1, -1, 0], [-1, 2.5, 0]], [0, 0], [np.inf, np.inf])
        bounds = [(None, None), (0.001, 5.0), (0.0001, 20.0)]
    else:
        starts, bounds = STARTS, BOUNDS

    def residual(theta):
        return (flow(theta, d, x, mode) - y).ravel()

    def jac(theta):
        return flow(theta, d, x, mode, derivative=True)[1]

    def objective(theta):
        errors = residual(theta)
        return errors @ errors / y.size, 2.0 * (jac(theta).T @ errors) / y.size

    candidates = []
    failures = []
    for i, start in enumerate(starts):
        if mode == "ab":
            result = minimize(objective, start, method="SLSQP", jac=True, bounds=bounds,
                              constraints=[region], options={"ftol": 1e-15, "maxiter": 1000})
            valid = admissible_ab(result.x, tol=1e-10)
        else:
            result = least_squares(residual, start, jac=jac, bounds=bounds,
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=1000)
            valid = True
        cost = float(np.mean(residual(result.x)**2))
        if not result.success or not valid or not np.isfinite(cost):
            failures.append((i, int(result.status)))
        else:
            candidates.append((cost, result.x))
    if not candidates:
        raise RuntimeError(f"No admissible fit for {mode} at profile R={r}, starts {failures}")
    cost, params = min(candidates, key=lambda pair: pair[0])
    return params, cost, failures


def conditioning(theta, d, x, mode):
    jac = flow(theta, d, x, mode, derivative=True)[1]
    singular = np.linalg.svd(jac, compute_uv=False)
    rank = int(np.count_nonzero(singular > singular[0] * max(jac.shape) * np.finfo(float).eps))
    return {"rank": rank, "condition_2": float(singular[0] / singular[-1]) if rank == 3 else None}


def identification():
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 0]))
    x = rng.uniform(0.15, 0.65, 256)
    z = rng.uniform(-1, 1, x.size)
    summary, profiles = {}, []
    for case in ("wide", "narrow", "constant", "boundary", "noisy"):
        d = 1.5 + {"narrow": 0.001, "constant": 0.0}.get(case, 0.45) * z
        truth = (0.8, 2.9 if case == "boundary" else 1.9, 1.2)
        y = generate(x, truth[0] * (truth[1] - d), truth[2])
        if case == "noisy":
            y += rng.normal(0, 0.01, y.shape)
        sr, loss_sr, fail_sr = fit(d, x, y)
        ab, loss_ab, fail_ab = fit(d, x, y, "ab")
        null, loss_null, fail_null = fit(d, x, y, "no_D")
        # At constant D only the fitted k and a are interpretable.
        diff = flow(sr, d, x) - flow(ab, d, x, "ab")
        item = {
            "generator_s_R_a": list(truth),
            "jacobian_sr_at_generator": conditioning(truth, d, x, "sr"),
            "jacobian_ab_at_generator": conditioning(to_ab(truth), d, x, "ab"),
            "fit_sr": sr.tolist() if case != "constant" else None,
            "fit_ab_as_sr": to_sr(ab).tolist() if case != "constant" else None,
            "fit_no_D_k_a": null.tolist(),
            "mse_sr": loss_sr, "mse_ab": loss_ab, "mse_no_D": loss_null,
            "max_abs_output_difference": float(np.max(np.abs(diff))),
            "failed_starts": {"sr": fail_sr, "ab": fail_ab, "no_D": fail_null},
        }
        for r in np.linspace(1, 2.5, 31):
            _, cost, failures = fit(d, x, y, "profile", r)
            profiles.append({"case": case, "R": round(float(r), 2), "mse": cost,
                             "failed_starts": len(failures)})
            if failures:
                item["failed_starts"][f"profile_{r:.2f}"] = failures
        summary[case] = item
    return summary, profiles
