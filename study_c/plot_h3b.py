"""Optional figures built from H3b result CSVs."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent / "design_artifacts"
LABELS = {
    "stationary": "Stable / Stationary", "drift": "Dérive / Drift",
    "break": "Rupture / Break", "output_noise": "Bruit sortie / Output noise",
    "x_noise": "Erreur x / x error", "D_noise": "Erreur D / D error",
    "xD_noise": "Erreurs x + D / x + D errors",
    "no_D": "Sans effet D / No D effect", "off_flow": "Hors modèle / Off-flow",
}


def read_rows(name):
    with (ROOT / f"h3b_{name}.csv").open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def draw_contrast(ax, rows, scenario, first, second, color, y, offset=0.0):
    row = next(r for r in rows if r["scenario"] == scenario
               and r["first"] == first and r["second"] == second)
    delta, low, high = (float(row[k]) for k in ("delta_rmse", "low", "high"))
    ax.plot([low, high], [y+offset, y+offset], color=color, lw=2.3,
            marker="|", ms=9, solid_capstyle="round")
    ax.plot(delta, y+offset, "o", color=color, ms=6)


def main():
    rows = read_rows("contrasts")
    scenarios = list(LABELS)
    navy, teal, amber = "#142e43", "#00796e", "#a85d00"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5,
                         "text.color": navy, "axes.labelcolor": navy,
                         "xtick.color": navy, "ytick.color": navy})
    fig, (top, bottom) = plt.subplots(1, 2, figsize=(15.5, 10.0))
    fig.subplots_adjust(left=.19, right=.98, top=.84, bottom=.19, wspace=.48)
    fig.text(.035, .955, "H3b  /  Budget égal · matched budget", fontsize=19, fontweight="bold")
    fig.text(.035, .913,
             "Ancre temporelle et base générique · Temporal anchor and generic nonlinear basis",
             fontsize=12.5)
    for ax in (top, bottom):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce5e9")
        ax.axvline(0, color=navy, lw=1.2)
        ax.set_yticks(range(len(scenarios)), [LABELS[s] for s in scenarios])
        ax.set_ylim(len(scenarios)-.5, -.5)
    for i, scenario in enumerate(scenarios):
        draw_contrast(top, rows, scenario, "flow_anchor_linear", "flow_frozen", teal, i)
        draw_contrast(bottom, rows, scenario, "history_flow", "history_linear", teal, i, -.13)
        draw_contrast(bottom, rows, scenario, "history_flow", "history_poly3", amber, i, .13)
    top.set_xlim(-.016, .004)
    top.set_xticks([-.015, -.010, -.005, 0, .005])
    top.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.3f}"))
    top.set_xlabel("Δ RMSE : flot avec ancre future − flot figé\nNegative favors anchor forecasting", labelpad=12)
    bottom.set_xlim(-.0011, .0011)
    bottom.set_xticks([-.001, -.0005, 0, .0005, .001])
    bottom.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.4f}"))
    bottom.set_xlabel("Δ RMSE de l’historique + TLog face aux régressions\nNegative favors history + TLog", labelpad=12)
    fig.legend(handles=[
        plt.Line2D([0], [0], color=teal, lw=2.4, marker="o",
                   label="vs histoire linéaire / vs linear history"),
        plt.Line2D([0], [0], color=amber, lw=2.4, marker="o",
                   label="vs base cubique / vs cubic basis"),
    ], frameon=False, loc="upper right", bbox_to_anchor=(.97, .89), ncol=2, fontsize=9)
    fig.text(.035, .054, "IC bootstrap apparié à 95 %  ·  4 096 trajectoires d’apprentissage et 4 096 test par scénario",
             fontsize=10)
    fig.text(.035, .031, "Paired bootstrap 95% intervals  ·  4,096 training and 4,096 test paths per scenario",
             fontsize=10)
    fig.savefig(ROOT / "h3b_r12.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
