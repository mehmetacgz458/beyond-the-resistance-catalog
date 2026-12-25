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

    One panel per antibiotic. Drawn as a lollipop rather than bars: the value
    axis is truncated, and a dot carries no area, so it cannot exaggerate the
    gaps.

    The stages are not summarised as percentages of one total. A percentage
    decomposition only means anything when every stage adds something, and on
    three of these four drugs the machine-learning stage subtracts. Averaging
    the gains across drugs would also let gentamicin's very large baseline gap
    speak for the other three.
    """
    table = pd.read_csv(RESULTS / "decomposition.csv")
    drugs = list(dict.fromkeys(table["antibiotic"]))
    labels = ["Naive rule", "Refined rule",
              "XGBoost\ngrouped CV", "XGBoost\nrandom CV"]
    colours = [INK_SOFT, ORANGE, BLUE, "#9bc4f2"]
    captions = ["better baseline design", "machine learning", "lineage leakage"]

    values = table["balanced_accuracy"]
    low, high = values.min() - 0.04, values.max() + 0.05

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.0), sharex=True)
    for ax, drug in zip(axes.ravel(), drugs):
        part = table[table["antibiotic"] == drug].reset_index(drop=True)
        scores = part["balanced_accuracy"].tolist()

        for index, (value, colour) in enumerate(zip(scores, colours)):
            ax.hlines(index, low, value, color=colour, linewidth=2.5, alpha=0.45)
            ax.plot(value, index, "o", markersize=10, color=colour,
                    markeredgecolor="white", markeredgewidth=1.5, zorder=3)
            ax.text(value + 0.005, index, f"{value:.3f}", va="center",
                    fontsize=9, color=INK)

        for index in range(1, len(scores)):
            ax.vlines(scores[index - 1], index - 1, index,
                      color=GRID, linewidth=1, zorder=1)
            gain = part.loc[index, "gain"]
            # A negative gain is the finding, not a glitch: the model did worse
            # than the rule it is being compared with.
            ax.text(max(scores[index - 1], scores[index]) + 0.005, index - 0.5,
                    f"{gain:+.3f}   {captions[index - 1]}",
                    ha="left", va="center", fontsize=8,
                    color=ORANGE if gain < 0 else INK_SOFT)

        ax.set_yticks(range(len(scores)))
        ax.set_yticklabels(labels, fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlim(low, high)
        ax.set_title(drug.capitalize() if drug != "trimethoprim-sulfamethoxazole"
                     else "Trimethoprim-sulfamethoxazole")
        _clean(ax, value_axis="x")

    for ax in axes[1]:
        ax.set_xlabel("Balanced accuracy")
    fig.suptitle("Almost all of the apparent advantage is baseline design",
                 fontsize=12, fontweight="bold", y=1.0)
    fig.text(0.5, -0.015,
             "Orange gains are negative: the model scored below the rule it is "
             "compared against. Only ciprofloxacin gains from the model.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig1_decomposition.png")
    plt.close(fig)


def fig_random_vs_grouped(out=FIGURES):
    """Figure 2: RQ1 and RQ2, one panel per antibiotic."""
    table = pd.read_csv(RESULTS / "rq1_rq2_scores.csv")
    drugs = list(dict.fromkeys(table["antibiotic"]))

    panels = {}
    for drug in drugs:
        part = table[table["antibiotic"] == drug]
        names, random_cv, grouped_cv = [], [], []
        for model in part[part["split"] != "-"]["model"].unique():
            rows = part[part["model"] == model]
            names.append("LogReg" if "Logistic" in model else model)
            random_cv.append(rows[rows["split"] == "random"]["balanced_accuracy"].iloc[0])
            grouped_cv.append(rows[rows["split"] == "grouped"]["balanced_accuracy"].iloc[0])
        best_rule = part[part["split"] == "-"]["balanced_accuracy"].max()
        panels[drug] = (names, random_cv, grouped_cv, best_rule)

    # One shared scale across panels. A per-panel scale would make the smallest
    # drop look like the largest.
    scores = [v for _, r, g, _ in panels.values() for v in r + g]
    span = max(scores) - min(scores)
    pad, offset = span * 0.30, span * 0.05
    low, high = min(scores) - pad, max(scores) + pad

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2), sharey=True)
    for ax, drug in zip(axes.ravel(), drugs):
        names, random_cv, grouped_cv, best_rule = panels[drug]
        positions = list(range(len(names)))

        # The rule is named in the legend rather than labelled in the plot
        # area: at this scale the line can pass within a thousandth of a
        # marker, and a floating label then reads as that marker's value.
        dashes = dict(color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)))
        if low < best_rule < high:
            ax.axhline(best_rule, label=f"Best rule  {best_rule:.3f}", **dashes)
        else:
            ax.plot([], [], label=f"Best rule  {best_rule:.3f}  (off scale)",
                    **dashes)

        for position, (a, b) in zip(positions, zip(random_cv, grouped_cv)):
            ax.vlines(position, b, a, color=GRID, linewidth=3, zorder=1)
            ax.plot(position, a, "o", markersize=10, color=BLUE, zorder=3,
                    markeredgecolor="white", markeredgewidth=1.5)
            ax.plot(position, b, "o", markersize=10, color=ORANGE, zorder=3,
                    markeredgecolor="white", markeredgewidth=1.5)
            ax.text(position, a + offset, f"{a:.3f}", ha="center", va="bottom",
                    fontsize=8.5, color=INK)
            ax.text(position, b - offset, f"{b:.3f}", ha="center", va="top",
                    fontsize=8.5, color=INK)

        ax.set_xticks(positions)
        ax.set_xticklabels(names)
        ax.set_xlim(-0.6, len(names) - 0.4)
        ax.set_ylim(low, high)
        ax.set_title(drug.capitalize() if drug != "trimethoprim-sulfamethoxazole"
                     else "Trimethoprim-sulfamethoxazole")
        ax.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.95,
                  edgecolor="none", borderpad=0.3, handlelength=1.8,
                  labelcolor=INK_SOFT)
        _clean(ax)

    for ax in axes[:, 0]:
        ax.set_ylabel("Balanced accuracy")

    # The two markers mean the same thing in all four panels, so they are named
    # once for the figure rather than four times inside it.
    marker = dict(marker="o", linestyle="none", markersize=8,
                  markeredgecolor="white", markeredgewidth=1.5)
    handles = [plt.Line2D([], [], color=BLUE, **marker),
               plt.Line2D([], [], color=ORANGE, **marker)]
    fig.legend(handles, ["Random CV", "Lineage-grouped CV"],
               loc="lower center", ncol=2, fontsize=9,
               bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("Scores fall when lineages are kept out of the training fold",
                 fontsize=12, fontweight="bold", y=1.0)
    fig.tight_layout()
    fig.savefig(out / "fig2_random_vs_grouped.png")
    plt.close(fig)


def fig_feature_sets(out=FIGURES):
    """Figure 3: leakage lives in the non-causal features, on every drug."""
    table = pd.read_csv(RESULTS / "rq3_feature_sets.csv")
    drugs = list(dict.fromkeys(table["antibiotic"]))
    order = ["Causal only", "Non-causal only", "All genes"]

    scores = pd.concat([table["random_cv"], table["grouped_cv"]])
    low, high = scores.min() - 0.03, scores.max() + 0.02

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.4), sharey=True)
    for ax, drug in zip(axes.ravel(), drugs):
        part = table[table["antibiotic"] == drug].reset_index(drop=True)
        labels = []
        for position, row in enumerate(part.itertuples()):
            ax.vlines(position, row.grouped_cv, row.random_cv,
                      color=GRID, linewidth=3, zorder=1)
            ax.plot(position, row.random_cv, "o", markersize=10, color=BLUE,
                    zorder=3, markeredgecolor="white", markeredgewidth=1.5)
            ax.plot(position, row.grouped_cv, "o", markersize=10, color=ORANGE,
                    zorder=3, markeredgecolor="white", markeredgewidth=1.5)
            # Where the two scores nearly coincide - which is the finding for
            # the causal sets - labels drawn at the dots overlap into an
            # unreadable smudge. They are pushed to a minimum separation and
            # the dots are left where the data puts them.
            gap = (high - low) * 0.030
            if abs(row.random_cv - row.grouped_cv) < gap * 2:
                centre = (row.random_cv + row.grouped_cv) / 2
                above = row.random_cv >= row.grouped_cv
                random_y = centre + (gap if above else -gap)
                grouped_y = centre - (gap if above else -gap)
            else:
                random_y, grouped_y = row.random_cv, row.grouped_cv
            ax.text(position + 0.14, random_y, f"{row.random_cv:.3f}",
                    ha="left", va="center", fontsize=8, color=INK)
            ax.text(position + 0.14, grouped_y, f"{row.grouped_cv:.3f}",
                    ha="left", va="center", fontsize=8, color=INK)
            ax.text(position - 0.14, (row.random_cv + row.grouped_cv) / 2,
                    f"{row.leakage:+.3f}", ha="right", va="center",
                    fontsize=8.5, color=INK_SOFT, fontweight="bold")
            name = row.feature_set.split(" (")[0]
            labels.append(f"{name}\n({row.n_features})")

        ax.set_xticks(range(len(part)))
        ax.set_xticklabels(labels, fontsize=8.5)
        ax.set_xlim(-0.7, len(part) - 0.3)
        ax.set_ylim(low, high)
        ax.set_title(drug.capitalize() if drug != "trimethoprim-sulfamethoxazole"
                     else "Trimethoprim-sulfamethoxazole")
        _clean(ax)

    for ax in axes[:, 0]:
        ax.set_ylabel("Balanced accuracy")

    marker = dict(marker="o", linestyle="none", markersize=8,
                  markeredgecolor="white", markeredgewidth=1.5)
    fig.legend([plt.Line2D([], [], color=BLUE, **marker),
                plt.Line2D([], [], color=ORANGE, **marker)],
               ["Random CV", "Lineage-grouped CV"],
               loc="lower center", ncol=2, fontsize=9,
               bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("Lineage leakage is a property of the feature set, not the model",
                 fontsize=12, fontweight="bold", y=1.0)
    fig.text(0.5, -0.055,
             "The bold number is the leakage: how much the score falls when "
             "relatives are separated. Averaged over the four drugs it is "
             "-0.003 for causal genes and -0.034 for non-causal ones.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig3_feature_sets.png")
    plt.close(fig)


def fig_shap(out=FIGURES, top_n=15):
    """Figure 4: which genes the ciprofloxacin model relies on."""
    series = pd.read_csv(RESULTS / "shap_importance_ciprofloxacin.csv", index_col=0).iloc[:, 0]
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


def _drug_label(drug: str) -> str:
    return ("Trimethoprim-\nsulfamethoxazole"
            if drug == "trimethoprim-sulfamethoxazole" else drug.capitalize())


def fig_held_out(out=FIGURES):
    """Figure 6: the headline, measured on lineages no model ever saw.

    Cross-validation reuses the same isolates for fitting and scoring across
    folds. This is a single held-out set, split on SNP cluster, scored once.
    It is the number to quote.
    """
    table = pd.read_csv(RESULTS / "held_out_scores.csv")
    drugs = list(dict.fromkeys(table["antibiotic"]))
    series = [("rule_naive", "Naive rule", INK_SOFT),
              ("rule_refined", "Refined rule", ORANGE),
              ("model_xgboost", "XGBoost", BLUE)]

    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    for position, drug in enumerate(drugs):
        part = table[table["antibiotic"] == drug]
        scores = {key: part[part["predictor"] == key]["balanced_accuracy"].iloc[0]
                  for key, _, _ in series}
        ax.hlines(position, min(scores.values()), max(scores.values()),
                  color=GRID, linewidth=3, zorder=1)
        for (key, label, colour) in series:
            ax.plot(scores[key], position, "o", markersize=11, color=colour,
                    markeredgecolor="white", markeredgewidth=1.5, zorder=3,
                    label=label if position == 0 else None)

        # Only the winner is labelled. A number on every dot turns four rows
        # into twelve numbers and the reader stops reading them.
        best = max(scores, key=scores.get)
        ax.text(scores[best] + 0.006, position, f"{scores[best]:.3f}",
                va="center", fontsize=9, color=INK, fontweight="bold")
        worst = min(scores, key=scores.get)
        ax.text(scores[worst] - 0.006, position, f"{scores[worst]:.3f}",
                va="center", ha="right", fontsize=8.5, color=INK_SOFT)

    short = {"trimethoprim-sulfamethoxazole": "TMP-SMX"}
    ax.set_yticks(range(len(drugs)))
    ax.set_yticklabels([short.get(d, d.capitalize()) for d in drugs], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Balanced accuracy on held-out lineages")
    ax.set_xlim(0.69, 0.98)
    _clean(ax, value_axis="x")

    # Outside the axes: inside, the legend box landed on the bottom row and
    # covered both its markers and its value labels.
    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3,
               fontsize=8.5, bbox_to_anchor=(0.5, 0.945), frameon=False)
    fig.suptitle("The model beats the rule on one antibiotic in four",
                 fontsize=12, fontweight="bold", y=1.03)
    fig.text(0.5, -0.06,
             "319 isolates held out of training, split on SNP cluster so no "
             "relative of a held-out isolate was trained on.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig6_held_out.png")
    plt.close(fig)


def fig_cross_cohort(out=FIGURES):
    """Figure 7: a model carries its training cohort with it; a rule does not.

    Both models in each row are scored on the same held-out isolates, so the
    gap between them is a difference in what they were trained on and nothing
    else.
    """
    table = pd.read_csv(RESULTS / "cross_cohort.csv")
    # Eight rows of two-line labels: the full name of the combination drug
    # would wrap again and push the plot area into a strip.
    short = {"trimethoprim-sulfamethoxazole": "TMP-SMX"}
    labels = [f'{short.get(row.antibiotic, row.antibiotic.capitalize())}\n'
              f'tested on {"USA" if row.test_cohort == "usa" else "non-USA"}'
              for row in table.itertuples()]

    fig, ax = plt.subplots(figsize=(8.8, 6.2))
    for position, row in enumerate(table.itertuples()):
        ax.hlines(position, row.other_cohort_model, row.own_cohort_model,
                  color=GRID, linewidth=3, zorder=1)
        ax.annotate("", xy=(row.other_cohort_model, position),
                    xytext=(row.own_cohort_model, position),
                    arrowprops=dict(arrowstyle="-|>", color=GRID,
                                    linewidth=0, mutation_scale=14))
        ax.plot(row.own_cohort_model, position, "o", markersize=10, color=BLUE,
                markeredgecolor="white", markeredgewidth=1.5, zorder=3,
                label="Model trained on this cohort" if position == 0 else None)
        ax.plot(row.other_cohort_model, position, "o", markersize=10,
                color=ORANGE, markeredgecolor="white", markeredgewidth=1.5,
                zorder=3,
                label="Model trained on the other cohort" if position == 0 else None)
        ax.plot(row.rule_refined, position, "D", markersize=7, color=INK_SOFT,
                markeredgecolor="white", markeredgewidth=1.2, zorder=4,
                label="Refined rule" if position == 0 else None)
        ax.text(min(row.other_cohort_model, row.rule_refined) - 0.008, position,
                f"{row.transfer_drop:+.3f}", ha="right", va="center",
                fontsize=8.5, color=INK_SOFT, fontweight="bold")

    ax.set_yticks(range(len(table)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Balanced accuracy on the same held-out isolates")
    ax.set_xlim(0.66, 1.0)
    _clean(ax, value_axis="x")

    # Outside the axes: inside, the legend box sat over the last two rows and
    # hid one of their markers.
    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3,
               fontsize=8.5, bbox_to_anchor=(0.5, 0.955), frameon=False)
    fig.suptitle("A model carries its training cohort with it; the rule does not",
                 fontsize=12, fontweight="bold", y=1.015)
    fig.text(0.5, -0.035,
             "The bold number is the cost of moving the model to the other "
             "cohort. The rule, written from the mechanism rather than fitted "
             "to a sample, scores the same wherever it is applied.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig7_cross_cohort.png")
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
    fig_held_out()
    fig_cross_cohort()
    print(f"Figures written to {FIGURES}")


def shap_bar(top_features, drug: str, probability: float | None = None,
             ax=None):
    """Horizontal bars for the genes that moved one isolate's prediction.

    Replaces a table of SHAP numbers. A table makes the reader do two jobs the
    chart does for them: rank the genes by size and compare their signs. The
    bars are diverging by direction - orange pushes the prediction toward
    resistant, blue toward susceptible - and each bar says whether the gene was
    actually found in the isolate, because a contribution from an absent gene
    means something different from one that is present.
    """
    _style()
    rows = sorted(top_features, key=lambda f: abs(f["shap"]))
    if ax is None:
        height = max(1.6, 0.42 * len(rows) + 0.9)
        _, ax = plt.subplots(figsize=(6.6, height))

    labels = [f'{r["gene"]}  ({"present" if r["present"] else "absent"})'
              for r in rows]
    values = [r["shap"] for r in rows]
    colours = [ORANGE if v > 0 else BLUE for v in values]

    bars = ax.barh(range(len(rows)), values, color=colours, height=0.62,
                   zorder=3)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=8.5)

    span = max((abs(v) for v in values), default=1) or 1
    for bar, value in zip(bars, values):
        offset = span * 0.04
        ax.text(value + (offset if value > 0 else -offset),
                bar.get_y() + bar.get_height() / 2, f"{value:+.2f}",
                va="center", ha="left" if value > 0 else "right",
                fontsize=8, color=INK_SOFT)

    ax.axvline(0, color=INK_SOFT, linewidth=0.9, zorder=4)
    ax.set_xlim(-span * 1.35, span * 1.35)
    ax.set_xlabel("← towards susceptible      contribution      towards resistant →",
                  fontsize=8.5, color=INK_SOFT, labelpad=8)
    ax.set_xticks([])
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)

    title = drug.capitalize()
    if probability is not None:
        title += f"  —  resistance probability {probability:.0%}"
    ax.set_title(title, loc="left", fontsize=10.5)
    return ax
