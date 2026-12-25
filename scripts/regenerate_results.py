"""Rebuild every number in the report from the committed code and data.

One command, one source of truth. Each table the report cites is written here
and nowhere else, so a figure cannot drift from the text and no value in the
thesis is typed by hand.

    python scripts/regenerate_results.py

Expects the models to exist (scripts or `train_all()`), and takes a few
minutes: the cross-validation experiments fit several hundred models.
"""

import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import (StratifiedGroupKFold, StratifiedKFold,
                                     cross_val_score)

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.data import extract_genes, load_dataset, load_raw_data
from src.datasets import DATASETS, raw_path
from src.models import (feature_set_for, load_model, load_training_data,
                        make_model, shared_gene_list)
from src.rules import ANTIBIOTICS, rule_predictions

RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)
GENES = shared_gene_list()
SEED = 0


def log(message):
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def load(name):
    X, y, groups, _ = load_dataset(raw_path(name), ANTIBIOTICS, genes=GENES)
    raw = load_raw_data(raw_path(name)).set_index("BioSample")
    gene_sets = {b: extract_genes(c) for b, c in raw["AMR genotypes"].items()}
    return X, y, groups, gene_sets


DATA = {name: load(name) for name in DATASETS}
log(f"loaded {len(DATA)} datasets, {len(GENES)} shared gene features")


def confusion(prediction, truth):
    prediction, truth = np.asarray(prediction, bool), np.asarray(truth, bool)
    tp = int((prediction & truth).sum()); fp = int((prediction & ~truth).sum())
    fn = int((~prediction & truth).sum()); tn = int((~prediction & ~truth).sum())
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    prec = tp / (tp + fp) if tp + fp else 0.0
    return dict(tp=tp, fp=fp, fn=fn, tn=tn,
                accuracy=round((tp + tn) / len(truth), 4),
                sensitivity=round(sens, 4), specificity=round(spec, 4),
                f1=round(2 * prec * sens / (prec + sens), 4) if prec + sens else 0.0,
                balanced_accuracy=round((sens + spec) / 2, 4))


def cv_score(X, y, groups, estimator, grouped):
    splitter = (StratifiedGroupKFold(5, shuffle=True, random_state=SEED) if grouped
                else StratifiedKFold(5, shuffle=True, random_state=SEED))
    folds = [balanced_accuracy_score(y[te], estimator().fit(X[tr], y[tr]).predict(X[te]))
             for tr, te in splitter.split(X, y, groups=groups)]
    return float(np.mean(folds))


# --- 1. held-out scores ---------------------------------------------------

log("held-out scores")
rows = []
for name in DATASETS:
    X, y, _, gene_sets = DATA[name]
    test = load_training_data(name)["test_isolates"]
    for drug in ANTIBIOTICS:
        ids = [i for i in test if not np.isnan(y.loc[i, drug])]
        truth = [bool(y.loc[i, drug]) for i in ids]
        sets = [gene_sets[i] for i in ids]
        bundle = load_model(drug, name)
        model = bundle["model"].predict_proba(X.loc[ids, bundle["features"]])[:, 1] >= 0.5
        for predictor, prediction in (
                ("rule_naive", rule_predictions(sets, drug, naive=True)),
                ("rule_refined", rule_predictions(sets, drug)),
                ("model_xgboost", model)):
            rows.append(dict(dataset=name, antibiotic=drug, predictor=predictor,
                             n=len(ids), resistant_rate=round(float(np.mean(truth)), 3),
                             **confusion(prediction, truth)))
pd.DataFrame(rows).to_csv(RESULTS / "held_out_scores.csv", index=False)

# --- 2. random against lineage-grouped CV ---------------------------------

log("RQ1 and RQ2: random against lineage-grouped cross-validation")
logistic = lambda: LogisticRegression(max_iter=2000)
rows = []
for name in DATASETS:
    X, y, groups, gene_sets = DATA[name]
    for drug in ANTIBIOTICS:
        ids = y.index[y[drug].notna()]
        truth = y.loc[ids, drug].astype(int).to_numpy()
        gg = groups.loc[ids].to_numpy()
        sets = [gene_sets[i] for i in ids]
        for label, naive in (("Rule (naive)", True), ("Rule (refined)", False)):
            prediction = np.array(rule_predictions(sets, drug, naive=naive))
            rows.append(dict(dataset=name, antibiotic=drug, model=label, split="-",
                             f1=round(f1_score(truth, prediction), 3),
                             balanced_accuracy=round(
                                 balanced_accuracy_score(truth, prediction), 3)))
        matrix = X.loc[ids, feature_set_for(drug, GENES)].to_numpy()
        for label, estimator in (("Logistic Regression", logistic),
                                 ("XGBoost", make_model)):
            for split, grouped in (("random", False), ("grouped", True)):
                rows.append(dict(dataset=name, antibiotic=drug, model=label,
                                 split=split, f1=None,
                                 balanced_accuracy=round(
                                     cv_score(matrix, truth, gg, estimator, grouped), 3)))
    log(f"  {name} done")
pd.DataFrame(rows).to_csv(RESULTS / "rq1_rq2_scores.csv", index=False)

# --- 3. feature sets ------------------------------------------------------

log("RQ3: causal, non-causal and all genes")
rows = []
for name in DATASETS:
    X, y, groups, _ = DATA[name]
    for drug in ANTIBIOTICS:
        ids = y.index[y[drug].notna()]
        truth = y.loc[ids, drug].astype(int).to_numpy()
        gg = groups.loc[ids].to_numpy()
        for key, label in (("causal", "Causal only"),
                           ("non_causal", "Non-causal only"),
                           ("all", "All genes")):
            features = feature_set_for(drug, GENES, key)
            if not features:
                continue
            matrix = X.loc[ids, features].to_numpy()
            random_cv = cv_score(matrix, truth, gg, make_model, False)
            grouped_cv = cv_score(matrix, truth, gg, make_model, True)
            rows.append(dict(dataset=name, antibiotic=drug,
                             feature_set=f"{label} ({len(features)} features)",
                             n_features=len(features),
                             random_cv=round(random_cv, 3),
                             grouped_cv=round(grouped_cv, 3),
                             leakage=round(grouped_cv - random_cv, 3)))
    log(f"  {name} done")
features_table = pd.DataFrame(rows)
features_table.to_csv(RESULTS / "rq3_feature_sets.csv", index=False)

# --- 4. decomposition -----------------------------------------------------

log("decomposition")
scores = pd.read_csv(RESULTS / "rq1_rq2_scores.csv")
rows = []
for name in DATASETS:
    for drug in ANTIBIOTICS:
        part = scores[(scores.dataset == name) & (scores.antibiotic == drug)]
        causal = features_table[(features_table.dataset == name)
                                & (features_table.antibiotic == drug)
                                & features_table.feature_set.str.startswith("Causal")]
        if part.empty or causal.empty:
            continue
        stages = [
            ("1. Naive rule",
             part[part.model == "Rule (naive)"].balanced_accuracy.iloc[0]),
            ("2. Refined rule",
             part[part.model == "Rule (refined)"].balanced_accuracy.iloc[0]),
            ("3. XGBoost, causal genes, grouped CV", causal.grouped_cv.iloc[0]),
            ("4. XGBoost, causal genes, random CV", causal.random_cv.iloc[0]),
        ]
        previous = None
        for stage, value in stages:
            rows.append(dict(dataset=name, antibiotic=drug, stage=stage,
                             balanced_accuracy=round(value, 3),
                             gain=None if previous is None else round(value - previous, 3)))
            previous = value
pd.DataFrame(rows).to_csv(RESULTS / "decomposition.csv", index=False)

# --- 5. how often the two datasets disagree -------------------------------

log("cross-dataset disagreement over every held-out isolate")
names = list(DATASETS)
rows, per_drug = [], {d: Counter() for d in ANTIBIOTICS}
total = 0
for home in names:
    _, y_home, _, gene_sets = DATA[home]
    for biosample in load_training_data(home)["test_isolates"]:
        genes_here = gene_sets[biosample]
        vector = pd.DataFrame([[1 if g in genes_here else 0 for g in GENES]],
                              columns=GENES)
        split = rule_clash = 0
        for drug in ANTIBIOTICS:
            calls = {}
            for name in names:
                bundle = load_model(drug, name)
                probability = bundle["model"].predict_proba(
                    vector[bundle["features"]])[0, 1]
                calls[name] = probability >= 0.5
            rule = rule_predictions([genes_here], drug)[0] == 1
            if len(set(calls.values())) > 1:
                split += 1; per_drug[drug]["datasets_split"] += 1
            elif next(iter(calls.values())) != rule:
                rule_clash += 1; per_drug[drug]["models_against_rule"] += 1
        rows.append((split, rule_clash))
        total += 1
    log(f"  {home} done")

split_any = sum(1 for s, _ in rows if s)
clash_any = sum(1 for _, r in rows if r)
summary = [dict(measure="isolates scored", count=total, share=1.0),
           dict(measure="datasets disagree on at least one antibiotic",
                count=split_any, share=round(split_any / total, 3)),
           dict(measure="both models disagree with the rule on at least one",
                count=clash_any, share=round(clash_any / total, 3)),
           dict(measure="no disagreement anywhere",
                count=sum(1 for s, r in rows if not s and not r),
                share=round(sum(1 for s, r in rows if not s and not r) / total, 3))]
for drug in ANTIBIOTICS:
    for key in ("datasets_split", "models_against_rule"):
        summary.append(dict(measure=f"{drug}: {key}", count=per_drug[drug][key],
                            share=round(per_drug[drug][key] / total, 3)))
pd.DataFrame(summary).to_csv(RESULTS / "dataset_disagreement.csv", index=False)

# --- 6. gene calling between the two sources ------------------------------

log("gene prevalence between the two sources")
counts = {}
for name in DATASETS:
    frame = load_raw_data(raw_path(name))
    tally = Counter()
    for cell in frame["AMR genotypes"]:
        tally.update(extract_genes(cell))
    counts[name] = (tally, len(frame))
rows = []
for gene in sorted({g for tally, _ in counts.values() for g in tally}):
    row = {"gene": gene}
    for name, (tally, n) in counts.items():
        row[f"{name}_isolates"] = tally.get(gene, 0)
        row[f"{name}_share"] = round(tally.get(gene, 0) / n, 4)
    shares = [row[f"{n}_share"] for n in DATASETS]
    row["abs_difference"] = round(max(shares) - min(shares), 4)
    if max(shares) >= 0.02:
        rows.append(row)
pd.DataFrame(rows).sort_values("abs_difference", ascending=False).to_csv(
    RESULTS / "gene_calling_comparison.csv", index=False)

# --- 7. can a model tell the sources apart? -------------------------------

log("source separability")
frames, labels, groups = [], [], []
for index, name in enumerate(names):
    X, _, g, _ = DATA[name]
    frames.append(X); labels += [index] * len(X)
    groups += [f"{name}:{v}" for v in g]
separability = cross_val_score(
    make_model(), pd.concat(frames).to_numpy(), np.array(labels),
    groups=np.array(groups),
    cv=StratifiedGroupKFold(5, shuffle=True, random_state=SEED),
    scoring="balanced_accuracy").mean()
pd.DataFrame([dict(measure="source identifiable from gene profile",
                   balanced_accuracy=round(float(separability), 3),
                   chance=0.5)]).to_csv(RESULTS / "source_separability.csv",
                                        index=False)

# --- 8. SHAP importance ---------------------------------------------------

log("SHAP importance for ciprofloxacin")
import shap
X, y, _, _ = DATA["ncbi"]
bundle = load_model("ciprofloxacin", "ncbi")
ids = y.index[y["ciprofloxacin"].notna()]
values = shap.TreeExplainer(bundle["model"]).shap_values(X.loc[ids, bundle["features"]])
pd.Series(np.abs(values).mean(axis=0), index=bundle["features"]).sort_values(
    ascending=False).to_frame("mean_abs_shap").to_csv(
    RESULTS / "shap_importance_ciprofloxacin.csv")

# --- 9. does lineage density or lineage count drive the leakage? ----------
#
# Section 3.3 of the report asks why the EBI data leaks less than the NCBI
# data even though far more of its isolates have a relative. Restricting both
# datasets to isolates that DO have a relative removes density as a variable
# and leaves the number of lineages as the difference.

log("lineage density against lineage count")
rows = []
for name in DATASETS:
    X, y, groups, _ = DATA[name]
    sizes = groups.value_counts()
    related = groups.index[groups.map(sizes) >= 2]
    for drug in ANTIBIOTICS:
        ids = [i for i in y.index[y[drug].notna()] if i in set(related)]
        truth = y.loc[ids, drug].astype(int).to_numpy()
        gg = groups.loc[ids].to_numpy()
        if len(set(truth)) < 2:
            continue
        features = feature_set_for(drug, GENES, "all")
        values = X.loc[ids, features].to_numpy()
        rand = cv_score(values, truth, gg, make_model, grouped=False)
        grouped_score = cv_score(values, truth, gg, make_model, grouped=True)
        rows.append(dict(dataset=name, antibiotic=drug, n=len(ids),
                         lineages=int(pd.Series(gg).nunique()),
                         random_cv=round(rand, 3),
                         grouped_cv=round(grouped_score, 3),
                         leakage=round(grouped_score - rand, 3)))
    log(f"  {name} done")
density = pd.DataFrame(rows)
density.to_csv(RESULTS / "lineage_density.csv", index=False)
for name in DATASETS:
    part = density[density.dataset == name]
    share = float((DATA[name][2].map(DATA[name][2].value_counts()) >= 2).mean())
    log(f"  {name}: {share:.0%} of isolates have a relative, "
        f"{part.lineages.mean():.0f} lineages on average, "
        f"mean leakage {part.leakage.mean():+.3f}")

log("done - every table in results/ is rebuilt")
print("\nFiles written:")
for path in sorted(RESULTS.glob("*.csv")):
    print(f"  {path.relative_to(ROOT)}")
