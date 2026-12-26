"""Generate the report figures from the saved result tables."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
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

# Short names for charts where the full combination name would wrap.
DISPLAY_SHORT = {"trimethoprim-sulfamethoxazole": "TMP-SMX"}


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
    """Figure 1: where the apparent advantage comes from.

    Three stages, eight points each: every antibiotic in every dataset. Drawn
    this way rather than as eight small panels because the claim is about the
    stages, and a reader comparing stages should not have to hold eight panels
    in their head.

    The gains are not turned into percentages of a total. A percentage split
    only means something when every stage adds something, and the machine
    learning stage subtracts on five of the eight.
    """
    table = pd.read_csv(RESULTS / "decomposition.csv").dropna(subset=["gain"])
    stages = {"2. Refined rule": "Baseline design\n(naive rule to refined rule)",
              "3. XGBoost, causal genes, grouped CV": "Machine learning\n(refined rule to model)",
              "4. XGBoost, causal genes, random CV": "Lineage leakage\n(grouped CV to random CV)"}
    datasets = list(dict.fromkeys(table["dataset"]))
    colours = dict(zip(datasets, (BLUE, ORANGE, AQUA)))

    fig, ax = plt.subplots(figsize=(8.6, 3.6))
    ax.axvline(0, color=INK_SOFT, linewidth=1, zorder=2)

    for position, (stage, label) in enumerate(stages.items()):
        part = table[table["stage"] == stage]
        if part.empty:
            continue
        ax.hlines(position, part["gain"].min(), part["gain"].max(),
                  color=GRID, linewidth=3, zorder=1)
        for dataset in datasets:
            subset = part[part["dataset"] == dataset]
            ax.plot(subset["gain"], [position] * len(subset), "o", markersize=9,
                    color=colours[dataset], alpha=0.85, markeredgecolor="white",
                    markeredgewidth=1.2, zorder=3,
                    label=dataset.upper() if position == 0 else None)
        mean = part["gain"].mean()
        ax.plot(mean, position, "|", markersize=20, markeredgewidth=2.5,
                color=INK, zorder=4, label="mean" if position == 0 else None)
        ax.text(mean, position - 0.32, f"{mean:+.3f}", fontsize=8.5, color=INK,
                fontweight="bold", va="bottom", ha="center")

    ax.set_yticks(range(len(stages)))
    ax.set_yticklabels(list(stages.values()), fontsize=8.5)
    ax.set_ylim(len(stages) - 0.45, -0.8)
    ax.set_xlabel("Change in balanced accuracy")
    _clean(ax, value_axis="x")

    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.94), frameon=False)
    fig.suptitle("Almost all of the apparent advantage is baseline design",
                 fontsize=12, fontweight="bold", y=1.04)
    fig.text(0.5, -0.10,
             "One dot per antibiotic per dataset. Points left of the line are "
             "stages that cost accuracy rather than adding it: machine "
             "learning is negative on five of the eight. The single large "
             "positive, +0.17, is EBI trimethoprim-sulfamethoxazole, where the "
             "rule fails because that source calls few dfr genes - a broken "
             "baseline, not a modelling gain. Without it the mean is near zero.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig1_decomposition.png")
    plt.close(fig)


def fig_random_vs_grouped(out=FIGURES):
    """Figure 2: RQ1 and RQ2, one panel per dataset."""
    table = pd.read_csv(RESULTS / "rq1_rq2_scores.csv")
    datasets = list(dict.fromkeys(table["dataset"]))
    drugs = list(dict.fromkeys(table["antibiotic"]))

    scores = table[table["split"] != "-"]["balanced_accuracy"]
    pad = (scores.max() - scores.min()) * 0.22
    low, high = scores.min() - pad, scores.max() + pad

    fig, axes = plt.subplots(1, len(datasets), figsize=(11.0, 3.8), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, dataset in zip(axes, datasets):
        part = table[table["dataset"] == dataset]
        for position, drug in enumerate(drugs):
            rows = part[(part.antibiotic == drug) & (part.model == "XGBoost")]
            random_cv = rows[rows.split == "random"].balanced_accuracy.iloc[0]
            grouped_cv = rows[rows.split == "grouped"].balanced_accuracy.iloc[0]
            rule = part[(part.antibiotic == drug)
                        & (part.model == "Rule (refined)")].balanced_accuracy.iloc[0]
            ax.hlines(position, grouped_cv, random_cv, color=GRID, linewidth=3,
                      zorder=1)
            ax.plot(random_cv, position, "o", markersize=10, color=BLUE,
                    markeredgecolor="white", markeredgewidth=1.5, zorder=3,
                    label="Random CV" if position == 0 and ax is axes[0] else None)
            ax.plot(grouped_cv, position, "o", markersize=10, color=ORANGE,
                    markeredgecolor="white", markeredgewidth=1.5, zorder=3,
                    label="Lineage-grouped CV" if position == 0 and ax is axes[0] else None)
            ax.plot(rule, position, "D", markersize=7, color=INK_SOFT,
                    markeredgecolor="white", markeredgewidth=1.2, zorder=4,
                    label="Refined rule" if position == 0 and ax is axes[0] else None)
            ax.text(min(grouped_cv, rule) - 0.006, position,
                    f"{grouped_cv - random_cv:+.3f}", va="center", ha="right",
                    fontsize=8, color=INK_SOFT, fontweight="bold")
        ax.set_yticks(range(len(drugs)))
        ax.set_yticklabels([DISPLAY_SHORT.get(d, d.capitalize()) for d in drugs],
                           fontsize=9)
        ax.set_xlim(low, high)
        ax.set_xlabel("Balanced accuracy")
        ax.set_title(dataset.upper())
        _clean(ax, value_axis="x")
    axes[0].set_ylim(len(drugs) - 0.5, -0.5)

    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.99), frameon=False)
    fig.suptitle("Scores fall when lineages are kept out of the training fold",
                 fontsize=12, fontweight="bold", y=1.10)
    fig.text(0.5, -0.09,
             "XGBoost on all genes. The bold number is the leakage; the grey "
             "diamond is the refined rule, which uses no training data at all.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig2_random_vs_grouped.png")
    plt.close(fig)


def fig_feature_sets(out=FIGURES):
    """Figure 3: leakage lives in the non-causal features.

    One panel rather than eight. The claim is about feature sets, not about
    any particular drug, and the point is that every drug in every dataset
    lands in the same place: a column of dots is the evidence, where a grid of
    panels would make the reader assemble it.
    """
    table = pd.read_csv(RESULTS / "rq3_feature_sets.csv")
    table["set"] = table["feature_set"].str.replace(r"\s*\(.*", "", regex=True)
    order = ["Causal only", "Non-causal only", "All genes"]
    datasets = list(dict.fromkeys(table["dataset"]))
    colours = dict(zip(datasets, (BLUE, ORANGE, AQUA)))

    fig, ax = plt.subplots(figsize=(8.4, 3.4))
    ax.axvline(0, color=INK_SOFT, linewidth=1, zorder=2)

    for position, name in enumerate(order):
        part = table[table["set"] == name]
        if part.empty:
            continue
        mean = part["leakage"].mean()
        ax.hlines(position, part["leakage"].min(), part["leakage"].max(),
                  color=GRID, linewidth=3, zorder=1)
        for dataset in datasets:
            subset = part[part["dataset"] == dataset]
            ax.plot(subset["leakage"], [position] * len(subset), "o",
                    markersize=9, color=colours[dataset], alpha=0.85,
                    markeredgecolor="white", markeredgewidth=1.2, zorder=3,
                    label=dataset.upper() if position == 0 else None)
        ax.plot(mean, position, "|", markersize=20, markeredgewidth=2.5,
                color=INK, zorder=4,
                label="mean" if position == 0 else None)
        # The mean label sits on its own marker, not at a fixed x: at a fixed
        # x it floated away from the row it belonged to.
        ax.text(mean, position - 0.26, f"{mean:+.3f}", fontsize=8.5,
                color=INK, fontweight="bold", va="bottom", ha="center")

    ax.set_yticks(range(len(order)))
    # The causal set is a different size for every drug, so a mean would read
    # as a fixed count that no model actually used: show the range instead.
    def _count(name):
        counts = table[table["set"] == name].n_features
        low, high = int(counts.min()), int(counts.max())
        return f"{low} features" if low == high else f"{low}-{high} features"

    ax.set_yticklabels([f"{name}\n({_count(name)})" for name in order],
                       fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Leakage: how far the score falls when relatives are kept "
                  "out of the training fold")
    ax.set_xlim(-0.085, 0.017)
    ax.set_ylim(len(order) - 0.45, -0.75)
    _clean(ax, value_axis="x")

    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.94), frameon=False)
    fig.suptitle("Leakage is a property of the feature set, not of the model",
                 fontsize=12, fontweight="bold", y=1.04)
    fig.text(0.5, -0.07,
             "One dot per antibiotic per dataset: eight dots a row. Genes with "
             "a known mechanism against the drug barely move; genes without "
             "one carry the leakage, in both datasets independently.",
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
    """Figure 6: the headline, on lineages no model ever saw.

    One panel per dataset, scored once on its own held-out set.
    """
    table = pd.read_csv(RESULTS / "held_out_scores.csv")
    datasets = list(dict.fromkeys(table["dataset"]))
    drugs = list(dict.fromkeys(table["antibiotic"]))
    series = [("rule_naive", "Naive rule", INK_SOFT),
              ("rule_refined", "Refined rule", ORANGE),
              ("model_xgboost", "XGBoost", BLUE)]

    fig, axes = plt.subplots(1, len(datasets), figsize=(11.5, 3.6), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, dataset in zip(axes, datasets):
        part = table[table["dataset"] == dataset]
        for position, drug in enumerate(drugs):
            scores = {key: part[(part.antibiotic == drug)
                                & (part.predictor == key)].balanced_accuracy.iloc[0]
                      for key, _, _ in series}
            ax.hlines(position, min(scores.values()), max(scores.values()),
                      color=GRID, linewidth=3, zorder=1)
            for key, label, colour in series:
                ax.plot(scores[key], position, "o", markersize=10, color=colour,
                        markeredgecolor="white", markeredgewidth=1.5, zorder=3,
                        label=label if position == 0 and ax is axes[0] else None)
            best = max(scores, key=scores.get)
            ax.text(scores[best] + 0.008, position, f"{scores[best]:.3f}",
                    va="center", fontsize=8.5, color=INK, fontweight="bold")
        ax.set_yticks(range(len(drugs)))
        ax.set_yticklabels([DISPLAY_SHORT.get(d, d.capitalize()) for d in drugs],
                           fontsize=9)
        ax.set_xlim(0.66, 1.03)
        ax.set_xlabel("Balanced accuracy")
        ax.set_title(dataset.upper())
        _clean(ax, value_axis="x")

    # Inverted once, not once per panel: the axes share a y axis, so a second
    # call puts the drugs back in the order they came in.
    axes[0].set_ylim(len(drugs) - 0.5, -0.5)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.99), frameon=False)
    wide = table.pivot_table(index=["dataset", "antibiotic"],
                             columns="predictor", values="balanced_accuracy")
    wins = int((wide["model_xgboost"] > wide["rule_refined"]).sum())
    words = {1: "one", 2: "two", 3: "three", 4: "four",
             5: "five", 6: "six", 7: "seven", 8: "eight"}
    fig.suptitle(f"The model beats the rule on {words.get(wins, wins)} of "
                 f"{words.get(len(wide), len(wide))} dataset-drug pairs",
                 fontsize=12, fontweight="bold", y=1.10)
    fig.text(0.5, -0.09,
             "Each dataset scored once on its own held-out isolates, split on "
             "SNP cluster. The bold value marks the best predictor in that row.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig6_held_out.png")
    plt.close(fig)


def fig_gene_calling(out=FIGURES, top_n=14):
    """Figure 7: the same species, called twice, by two groups.

    Drawn as paired dots rather than a scatter. Almost every discrepant gene
    is common in one source and near-absent in the other, so on a scatter they
    pile onto the axis and their labels overlap into a smear. One row a gene
    says the same thing and can be read.
    """
    table = pd.read_csv(RESULTS / "gene_calling_comparison.csv")

    # Judged on the ratio, not the difference: 28% against 1% is a different
    # call, 50% against 40% is a different population.
    ratio = (table["ncbi_share"] + 0.002) / (table["ebi_share"] + 0.002)
    discrepant = table[(ratio > 5) | (ratio < 0.2)]
    shown = discrepant.nlargest(top_n, "abs_difference").iloc[::-1]

    fig, ax = plt.subplots(figsize=(7.8, 0.34 * len(shown) + 2.0))
    for position, row in enumerate(shown.itertuples()):
        ax.hlines(position, row.ncbi_share, row.ebi_share, color=GRID,
                  linewidth=3, zorder=1)
        ax.plot(row.ncbi_share, position, "o", markersize=9, color=BLUE,
                markeredgecolor="white", markeredgewidth=1.3, zorder=3,
                label="NCBI" if position == 0 else None)
        ax.plot(row.ebi_share, position, "o", markersize=9, color=ORANGE,
                markeredgecolor="white", markeredgewidth=1.3, zorder=3,
                label="EBI" if position == 0 else None)
        left, right = sorted((row.ncbi_share, row.ebi_share))
        ax.text(right + 0.012, position, f"{right:.0%}", va="center",
                fontsize=8, color=INK)
        ax.text(left - 0.012, position, f"{left:.0%}", va="center", ha="right",
                fontsize=8, color=INK_SOFT)

    ax.set_yticks(range(len(shown)))
    ax.set_yticklabels(shown["gene"], fontsize=8.5)
    ax.set_xlim(-0.06, max(shown[["ncbi_share", "ebi_share"]].max()) + 0.10)
    ax.set_xlabel("Share of isolates the gene was called in")
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    _clean(ax, value_axis="x")

    handles, legend_labels = ax.get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=2, fontsize=8.5,
               bbox_to_anchor=(0.5, 0.955), frameon=False)
    fig.suptitle("The same species, called twice, by two groups",
                 fontsize=12, fontweight="bold", y=1.02)
    fig.text(0.5, -0.02,
             f"{len(discrepant)} of {len(table)} genes differ five-fold or more "
             f"between the sources; the {len(shown)} largest gaps are shown. "
             "Both ran AMRFinderPlus, with reference databases 17 months apart.",
             ha="center", fontsize=8.5, color=INK_SOFT)
    fig.tight_layout()
    fig.savefig(out / "fig7_gene_calling.png")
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
    fig_gene_calling()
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


def dataset_comparison(per_dataset: dict, labels: dict | None = None, ax=None):
    """One isolate scored by every dataset's models, side by side.

    `per_dataset` maps a dataset name to the dict predict_isolate returned for
    it. The rule is drawn once per antibiotic rather than once per dataset: it
    reads the isolate's genes and knows nothing about training data, so it
    gives the same answer whichever model is selected. Where the models part
    company and the rule does not, the disagreement is a property of what each
    model was trained on.
    """
    names = list(per_dataset)
    drugs = list(next(iter(per_dataset.values()))["predictions"])
    colours = {names[0]: BLUE}
    if len(names) > 1:
        colours[names[1]] = ORANGE
    for extra, colour in zip(names[2:], (AQUA, INK_SOFT)):
        colours[extra] = colour

    _style()
    if ax is None:
        _, ax = plt.subplots(figsize=(7.6, 0.52 * len(drugs) + 1.5))

    # The band is neutral grey on purpose: orange and blue are carrying the
    # dataset identity here, and a coloured background would make the reader
    # match a dot to a side rather than to its legend entry.
    ax.axvspan(0.5, 1, color=GRID, alpha=0.45, zorder=0)
    ax.axvline(0.5, color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)), zorder=2)

    for position, drug in enumerate(drugs):
        probabilities = {n: per_dataset[n]["predictions"][drug]["model"]["probability"]
                         for n in names}
        low, high = min(probabilities.values()), max(probabilities.values())
        ax.hlines(position, low, high, color=GRID, linewidth=3, zorder=1)

        # Two models that agree closely would draw one dot on top of the
        # other, and the reader would see a single dataset's answer. They are
        # nudged apart vertically; the row carries no data along that axis.
        # The threshold is the one the labels use, so whenever two labels are
        # close enough to collide their dots are already separated and each
        # label can sit at the height of the dot it belongs to.
        close = high - low < 0.06
        offsets = {name: (0.15 * (index - (len(names) - 1) / 2) * 2 if close else 0.0)
                   for index, name in enumerate(names)}
        for name in names:
            ax.plot(probabilities[name], position + offsets[name], "o",
                    markersize=11, color=colours[name], markeredgecolor="white",
                    markeredgewidth=1.5, zorder=3,
                    label=(labels or {}).get(name, name) if position == 0 else None)

        # Every value is written in its own dataset's colour, at its own dot's
        # height. An earlier version printed one shared "98%-99%" when the dots
        # were close: it named both values and identified neither, which is
        # the one thing this chart exists to show. A label near the right edge
        # flips to the inside so it cannot run into the rule note, and each
        # carries a white backing so the 50% line does not strike through it.
        backing = dict(facecolor="white", edgecolor="none", pad=1.2)

        def value_label(x, y, text, side, colour):
            """side: 'left' puts the text left of x, 'right' puts it right."""
            if side == "right" and x > 0.90:       # would hit the rule note
                side = "left"
            if side == "left" and x < 0.10:        # would run off the axis
                side = "right"
            shift = 0.022 if side == "right" else -0.022
            ax.text(x + shift, y, text, va="center",
                    ha="left" if side == "right" else "right",
                    fontsize=8.5, color=colour, fontweight="bold",
                    bbox=backing, zorder=5)

        for name in names:
            x = probabilities[name]
            # Close together: both labels go outside the pair, stacked at
            # their dots' heights. Far apart: each sits beside its own dot,
            # on the outer side, so the gap between them stays readable.
            side = "right" if close else ("right" if x == high else "left")
            anchor = high if close else x
            value_label(anchor, position + offsets[name], f"{x:.0%}", side,
                        colours[name])

        agree = len({p >= 0.5 for p in probabilities.values()}) == 1
        rule = per_dataset[names[0]]["predictions"][drug]["rule"]["call"]
        note = f"rule: {'R' if rule == 'R' else 'S'}"
        ax.text(1.04, position, note + ("" if agree else "   models disagree"),
                va="center", fontsize=8.5,
                color=INK_SOFT if agree else ORANGE,
                fontweight="normal" if agree else "bold")

    ax.set_yticks(range(len(drugs)))
    ax.set_yticklabels([DISPLAY_SHORT.get(d, d.capitalize()) for d in drugs],
                       fontsize=9)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(len(drugs) - 0.45, -0.55)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Probability of resistance    "
                  "(left of the dashed line the model calls it susceptible)",
                  fontsize=8.5, color=INK_SOFT, labelpad=8)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(axis="y", length=0)
    ax.grid(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.18), ncol=len(names),
              fontsize=8.5, frameon=False)
    return ax

