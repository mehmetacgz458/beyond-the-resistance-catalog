"""Generate the report figures from the saved result tables."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from .data import load_dataset
from .rules import find_qrdr_genes, find_pmqr_genes

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"

# Palette: one validated categorical set, assigned in fixed order.
BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
INK = "#191919"
INK_SOFT = "#666666"
GRID = "#e4e4e4"


def _style():
    """Shared figure styling: recessive axes, thin marks, readable text."""
    plt.rcParams.update({
        "figure.dpi": 200,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": GRID,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "xtick.color": INK_SOFT,
        "ytick.color": INK_SOFT,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "legend.frameon": False,
    })


def _clean(ax, value_axis="y"):
    """Remove chart junk and keep a single recessive grid on the value axis."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.set_axisbelow(True)
    ax.grid(axis=value_axis, color=GRID, linewidth=0.8)
    ax.tick_params(length=0)


def fig_decomposition(out=FIGURES):
    """Figure 1: where the apparent ML advantage actually comes from.

    Drawn as a lollipop rather than bars: the value axis is deliberately
    truncated, and a dot carries no area, so it cannot exaggerate the gaps.
    """
    table = pd.read_csv(RESULTS / "cipro_ayristirma.csv")
    labels = ["Naive rule\n(any QRDR mutation)",
              "Biology-informed rule\n(2+ QRDR or PMQR)",
              "XGBoost\nlineage-grouped CV",
              "XGBoost\nrandom CV"]
    values = table["balacc"].tolist()
    colours = [INK_SOFT, ORANGE, BLUE, "#9bc4f2"]
    left = 0.76

    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    for index, (value, colour) in enumerate(zip(values, colours)):
        ax.hlines(index, left, value, color=colour, linewidth=2.5, alpha=0.45)
        ax.plot(value, index, "o", markersize=11, color=colour,
                markeredgecolor="white", markeredgewidth=1.5, zorder=3)
        ax.text(value + 0.004, index, f"{value:.3f}", va="center",
                fontsize=9.5, color=INK)

    for index in range(1, len(values)):
        ax.vlines(values[index - 1], index - 1, index,
                  color=GRID, linewidth=1, zorder=1)

    gaps = ["+0.089   better baseline design",
            "+0.035   genuine ML contribution",
            "+0.009   lineage leakage"]
    for index, text in enumerate(gaps, start=1):
        ax.text(values[index - 1] + 0.004, index - 0.5, text,
                ha="left", va="center", fontsize=8, color=INK_SOFT)

    ax.set_yticks(range(len(values)), labels)
    ax.invert_yaxis()
    ax.set_xlim(left, 0.96)
    ax.set_xlabel("Balanced accuracy")
    ax.set_title("Ciprofloxacin: decomposing the apparent ML advantage")
    _clean(ax, value_axis="x")
    fig.savefig(out / "fig1_decomposition.png")
    plt.close(fig)


def fig_random_vs_grouped(out=FIGURES):
    """Figure 2: RQ1 and RQ2 for both antibiotics."""
    table = pd.read_csv(RESULTS / "rq1_rq2_sonuclar.csv")
    drugs = ["meropenem", "ciprofloxacin"]

    panels = {}
    for drug in drugs:
        part = table[table["antibiyotik"] == drug]
        models = part[part["bolme"] != "-"]["model"].unique()
        names, random, grouped = [], [], []
        for model in models:
            row_r = part[(part["model"] == model) & (part["bolme"] == "rastgele")]
            row_g = part[(part["model"] == model) & (part["bolme"] == "gruplu")]
            names.append("LogReg" if "Logistic" in model else model)
            random.append(row_r["balanced_accuracy"].iloc[0])
            grouped.append(row_g["balanced_accuracy"].iloc[0])
        panels[drug] = (names, random, grouped,
                        part[part["bolme"] == "-"]["balanced_accuracy"].max())

    # One shared scale, set by the model scores. A per-panel scale would make
    # the smaller drop look larger than the bigger one.
    model_scores = [v for _, r, g, _ in panels.values() for v in r + g]
    span = max(model_scores) - min(model_scores)
    pad, offset = span * 0.26, span * 0.05
    low, high = min(model_scores) - pad, max(model_scores) + pad

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0), sharey=True)
    for ax, drug in zip(axes, drugs):
        names, random, grouped, best_rule = panels[drug]
        positions = list(range(len(names)))

        # The rule is named in the panel legend rather than labelled inside the
        # plot area. At this scale the line can pass within a thousandth of a
        # marker, and a floating label then reads as that marker's value.
        dashes = dict(color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)))
        if low < best_rule < high:
            ax.axhline(best_rule, label=f"Best rule  {best_rule:.3f}", **dashes)
        else:
            ax.plot([], [], label=f"Best rule  {best_rule:.3f}  (below axis)",
                    **dashes)

        for position, (a, b) in zip(positions, zip(random, grouped)):
            ax.vlines(position, b, a, color=GRID, linewidth=3, zorder=1)
            ax.plot(position, a, "o", markersize=10, color=BLUE, zorder=3,
                    markeredgecolor="white", markeredgewidth=1.5)
            ax.plot(position, b, "o", markersize=10, color=ORANGE, zorder=3,
                    markeredgecolor="white", markeredgewidth=1.5)
            # Value above the upper dot, below the lower one: never crowded.
            ax.text(position, a + offset, f"{a:.3f}", ha="center", va="bottom",
                    fontsize=8.5, color=INK)
            ax.text(position, b - offset, f"{b:.3f}", ha="center", va="top",
                    fontsize=8.5, color=INK)

        ax.set_xticks(positions, names)
        ax.set_xlim(-0.6, len(names) - 0.4)
        ax.set_ylim(low, high)
        ax.set_title(drug.capitalize())
        _clean(ax)

    axes[0].set_ylabel("Balanced accuracy")
    for ax in axes:
        ax.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.95,
                  edgecolor="none", borderpad=0.3, handlelength=1.8,
                  labelcolor=INK_SOFT)

    # The two CV markers are the same in both panels, so they are named once
    # for the whole figure instead of twice inside it.
    marker = dict(marker="o", linestyle="none", markersize=8,
                  markeredgecolor="white", markeredgewidth=1.5)
    handles = [plt.Line2D([], [], color=BLUE, **marker),
               plt.Line2D([], [], color=ORANGE, **marker)]
    fig.legend(handles, ["Random CV", "Lineage-grouped CV"],
               loc="lower center", ncol=2, fontsize=9,
               bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("Scores fall when lineages are kept out of the training fold",
                 fontsize=11, fontweight="bold", y=1.03)
    fig.savefig(out / "fig2_random_vs_grouped.png")
    plt.close(fig)


def fig_feature_sets(out=FIGURES):
    """Figure 3: leakage lives in the non-causal features."""
    table = pd.read_csv(RESULTS / "rq3_ozellik_setleri.csv")
    labels = ["Causal genes only\n(19 features)",
              "Non-causal only\n(141 features)",
              "All genes\n(160 features)"]

    positions = list(range(len(table)))
    fig, ax = plt.subplots(figsize=(7.4, 4.2))

    for position, row in zip(positions, table.itertuples()):
        ax.vlines(position, row.gruplu, row.rastgele,
                  color=GRID, linewidth=3, zorder=1)
        ax.plot(position, row.rastgele, "o", markersize=11, color=BLUE, zorder=3,
                markeredgecolor="white", markeredgewidth=1.5,
                label="Random CV" if position == 0 else None)
        ax.plot(position, row.gruplu, "o", markersize=11, color=ORANGE, zorder=3,
                markeredgecolor="white", markeredgewidth=1.5,
                label="Lineage-grouped CV" if position == 0 else None)
        ax.text(position + 0.12, row.rastgele, f"{row.rastgele:.3f}",
                ha="left", va="center", fontsize=8.5, color=INK)
        ax.text(position + 0.12, row.gruplu, f"{row.gruplu:.3f}",
                ha="left", va="center", fontsize=8.5, color=INK)
        ax.text(position - 0.12, (row.rastgele + row.gruplu) / 2,
                f"{row.sizinti:+.3f}", ha="right", va="center",
                fontsize=9, color=INK_SOFT, fontweight="bold")

    ax.set_xticks(positions, labels)
    ax.set_xlim(-0.6, len(table) - 0.4)
    ax.set_ylim(0.845, 0.935)
    ax.set_ylabel("Balanced accuracy")
    ax.set_title("Lineage leakage is a property of the feature set, not the model")
    ax.legend(loc="lower left", fontsize=8)
    _clean(ax)
    fig.text(0.5, -0.02, "The length of each grey line is the leakage effect.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.savefig(out / "fig3_feature_sets.png")
    plt.close(fig)


def fig_shap(out=FIGURES, top_n=15):
    """Figure 4: which genes the ciprofloxacin model relies on."""
    series = pd.read_csv(RESULTS / "shap_onem_cipro.csv", index_col=0).iloc[:, 0]
    top = series.sort_values(ascending=False).head(top_n)[::-1]

    causal = set(find_qrdr_genes(series.index)) | set(find_pmqr_genes(series.index))
    colours = [BLUE if gene in causal else INK_SOFT for gene in top.index]

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    ax.barh(range(len(top)), top.values, color=colours, height=0.65)
    ax.set_yticks(range(len(top)), top.index)
    ax.set_xlabel("Mean |SHAP|")
    ax.set_title("Ciprofloxacin: the model's four strongest features are causal")
    _clean(ax, value_axis="x")

    for index, value in enumerate(top.values):
        ax.text(value + 0.02, index, f"{value:.2f}", va="center",
                fontsize=8, color=INK)

    handles = [plt.Rectangle((0, 0), 1, 1, color=BLUE),
               plt.Rectangle((0, 0), 1, 1, color=INK_SOFT)]
    ax.legend(handles, ["Causal (QRDR / PMQR)", "Correlated, not causal"],
              loc="lower right", fontsize=8)
    fig.savefig(out / "fig4_shap_importance.png")
    plt.close(fig)


def fig_qrdr_threshold(raw_path, out=FIGURES):
    """Figure 5: resistance is a threshold at two mutations, not a gradient."""
    X, y, _, _ = load_dataset(raw_path, ["ciprofloxacin"])
    mask = y["ciprofloxacin"].notna()
    qrdr = find_qrdr_genes(X.columns)

    counts = X.loc[mask, qrdr].sum(axis=1)
    labels_y = y.loc[mask, "ciprofloxacin"].astype(int)
    summary = (pd.DataFrame({"n_mutations": counts, "resistant": labels_y})
                 .groupby("n_mutations")["resistant"].agg(["count", "mean"]))

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    bars = ax.bar(summary.index.astype(str), summary["mean"] * 100,
                  color=BLUE, width=0.6)
    for bar, (_, row) in zip(bars, summary.iterrows()):
        ax.text(bar.get_x() + bar.get_width() / 2, row["mean"] * 100 + 2,
                f"{row['mean'] * 100:.0f}%", ha="center", fontsize=9, color=INK)
        ax.text(bar.get_x() + bar.get_width() / 2, 3,
                f"n={int(row['count'])}", ha="center", fontsize=8, color="white")

    ax.set_xlabel("Number of QRDR mutations (gyrA / parC)")
    ax.set_ylabel("Resistant (%)")
    ax.set_ylim(0, 112)
    ax.set_title("Ciprofloxacin resistance is a threshold, not a gradient")
    _clean(ax)
    fig.savefig(out / "fig5_qrdr_threshold.png")
    plt.close(fig)


def make_all(raw_path):
    """Build every figure into results/figures/."""
    _style()
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig_decomposition()
    fig_random_vs_grouped()
    fig_feature_sets()
    fig_shap()
    fig_qrdr_threshold(raw_path)
    print(f"Figures written to {FIGURES}")