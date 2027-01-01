"""Optional explanatory figure from the H3 CSVs. No model fitting."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent / "design_artifacts"


def table(name):
    with (ROOT / f"h3_{name}.csv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    data = [r for r in table("contrasts") if r["second"] == "persistence"]
    names = {
        "stationary": "Stable / Stationary", "drift": "Dérive / Drift",
        "break": "Rupture / Break", "noise": "Bruit / Noise",
        "missing": "Incomplet / Missing", "no_D": "Sans D / No D",
        "off_flow": "Hors modèle / Off-flow",
    }
    ink, teal, rust = "#142e43", "#00796e", "#aa3e19"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": ink,
                         "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink})
    fig, (a, b) = plt.subplots(2, 1, figsize=(11.5, 10.2))
    fig.subplots_adjust(left=.255, right=.96, top=.855, bottom=.12, hspace=.68)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
    fig.text(.042, .948, "H3    /    Prévision et identification   ·   Forecasting and identification",
             fontsize=18, fontweight="bold")
    fig.text(.042, .902, "01    Erreur future du flot moins persistance   /   Future RMSE of flow minus persistence",
             fontsize=13, fontweight="bold")
    a.grid(axis="x", color="#dbe5e9")
    a.axvline(0, color=ink, lw=1.2)
    for i, row in enumerate(data):
        x, lo, hi = (float(row[j]) for j in ("delta_rmse", "low", "high"))
        color = ink if abs(x) < 1e-12 else teal if x < 0 else rust
        a.plot([lo, hi], [i, i], color=color, lw=2.5, marker="|", ms=10)
        a.plot(x, i, "o", color=color, ms=7)
        label = f"{x:+.5f}" if abs(x) > 1e-12 else "≈ 0"
        a.annotate(label, (lo if x > .01 else hi, i), xytext=(-11 if x > .01 else 11, -4),
                   textcoords="offset points", ha="right" if x > .01 else "left", color=color,
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    a.set_yticks(range(len(data)), [names[r["scenario"]] for r in data])
    a.set_ylim(len(data)-.6, -.4)
    a.set_xlim(-.0105, .021)
    a.xaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{x:.3f}" if x else "0"))
    a.set_xlabel("←  Flot plus précis / Flow better                  Persistance plus précise / Persistence better  →",
                 labelpad=10)
    fig.text(.042, .458, "02    Coût après réajustement de s et a   /   Profile MSE after refitting s and a",
             fontsize=13, fontweight="bold")
    profile = table("profiles")
    series = [("wide", "Large / Wide", teal, "-"), ("narrow", "Étroit / Narrow", "#4355aa", "-"),
              ("constant", "Constant", "#6c8090", "--"), ("boundary", "Borne / Boundary", rust, "-"),
              ("noisy", "Bruit / Noisy", "#996426", ":")]
    for case, label, color, style in series:
        rows = [r for r in profile if r["case"] == case]
        b.semilogy([float(r["R"]) for r in rows],
                   [max(1e-12, float(r["mse"])) for r in rows], ls=style,
                   lw=2.4, label=label, color=color)
    b.set_xticks([1, 1.25, 1.5, 1.75, 1.9, 2, 2.25, 2.5])
    b.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1.0])
    b.set_xlim(1, 2.5)
    b.set_ylim(4e-13, 1)
    b.grid(color="#dbe5e9")
    b.legend(frameon=False, loc="center right", bbox_to_anchor=(-.09, .5), fontsize=10)
    b.set_xlabel("R", labelpad=5)
    fig.text(.042, .043, "Données synthétiques  ·  Intervalles bootstrap à 95 %  ·  Plancher graphique du coût à 10⁻¹²",
             fontsize=10)
    fig.text(.042, .022, "Synthetic data  ·  95% bootstrap intervals  ·  MSE clipped at 10⁻¹² for display only",
             fontsize=10)
    fig.savefig(ROOT / "h3_r11.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    main()
