"""Train and persist the production models."""

from pathlib import Path

import joblib
from xgboost import XGBClassifier

from .data import grouped_split, load_dataset, load_raw_data, select_genes
from .datasets import DATASETS, DEFAULT_DATASET, raw_path, select_rows
from .rules import ANTIBIOTICS, causal_genes_for

MODEL_DIR = Path(__file__).resolve().parent.parent / "models"

# Which feature set each deployed model is trained on.
#
# Every drug is trained on the full gene set, deliberately and uniformly. The
# project's central comparison is "does the model find anything the gene
# catalogue does not already contain?", and that question can only be asked of
# a model allowed to look outside the catalogue. Restricting meropenem to its
# causal genes - the carbapenemases - would make the model look at exactly what
# the rule looks at, and the comparison would answer nothing.
#
# This costs a little accuracy. Under lineage-grouped cross-validation the
# causal subset scores higher for every drug in both datasets - see
# results/rq3_feature_sets.csv, where its mean grouped score is 0.91 against
# 0.90 for the full set, and its leakage is an order of magnitude smaller. The
# cost is accepted because the full set is what lets the meropenem model reach
# the porin disruptions (ompK35/ompK36) that the rule misses - the one place in
# this project where the model demonstrably adds a mechanism the catalogue does
# not list.
#
# The causal-subset result is not discarded: it is reported as RQ3, measured by
# cross-validation over every labelled isolate in each dataset, and is the
# experiment that shows non-causal genes carry lineage signal rather than
# mechanism.
DEPLOYED_FEATURE_SET = {drug: "all" for drug in ANTIBIOTICS}

def feature_set_for(drug: str, genes: list[str],
                    feature_set: str | None = None) -> list[str]:
    """Columns the model for this drug is trained on.

    RQ3 showed that the causal subset generalises across lineages better than
    the full gene set: dropping the non-causal genes both raised the grouped
    score and removed almost all of the leakage. "all" and "non_causal" exist
    so that experiment can be re-run for every drug. Passing None uses the set
    DEPLOYED_FEATURE_SET records for this drug.
    """
    genes = list(genes)
    if feature_set is None:
        feature_set = DEPLOYED_FEATURE_SET[drug]
    causal = causal_genes_for(drug, genes)
    if feature_set == "causal":
        return causal
    if feature_set == "all":
        return genes
    if feature_set == "non_causal":
        remaining = set(causal)
        return [g for g in genes if g not in remaining]
    raise ValueError(f"Unknown feature set {feature_set!r}")


def make_model() -> XGBClassifier:
    """The gradient boosting configuration used throughout the project."""
    return XGBClassifier(
        n_estimators=400,
        max_depth=4,
        learning_rate=0.1,
        subsample=0.8,
        colsample_bytree=0.8,
        eval_metric="logloss",
        random_state=42,
        n_jobs=-1,
    )


def shared_gene_list(min_isolates: int = 10) -> list[str]:
    """The feature space every model is built in: one list, both datasets.

    A gene qualifies if it reaches the threshold in either dataset. Using one
    dataset's list would hand the other's models a handicap its rules do not
    have: the EBI data carries blaIMP-1, blaVIM-1 and blaOXA-245, which the
    rules recognise as carbapenemases but which fall below the threshold in the
    NCBI data. A model that cannot see a gene its own baseline can see is not
    being compared fairly.
    """
    genes: set[str] = set()
    for dataset in DATASETS:
        frame = load_raw_data(raw_path(dataset))
        genes.update(select_genes(select_rows(dataset, frame), min_isolates))
    return sorted(genes)


def train_and_save(dataset: str = DEFAULT_DATASET, model_root: Path = MODEL_DIR,
                   test_size: float = 0.2, seed: int = 0,
                   genes: list[str] | None = None) -> None:
    """Train one model per antibiotic for one dataset and store them.

    Training uses the training lineages only. The held-out isolates are the
    ones the interface offers for inspection, so every isolate a reader can
    click on is one no model was fitted to.
    """
    spec = DATASETS[dataset]
    genes = genes if genes is not None else shared_gene_list()
    X, y, groups, genes = load_dataset(raw_path(dataset), ANTIBIOTICS,
                                      select=spec["select"], genes=genes)
    train_ids, test_ids = grouped_split(groups, test_size, seed)
    model_dir = model_root / dataset
    model_dir.mkdir(parents=True, exist_ok=True)

    print(f"[{dataset}] {len(X)} isolates, {groups.nunique()} lineage groups")
    for drug in ANTIBIOTICS:
        labelled = y.index[y[drug].notna()]
        fit_ids = labelled.intersection(train_ids)
        features = feature_set_for(drug, genes)
        model = make_model().fit(X.loc[fit_ids, features],
                                 y.loc[fit_ids, drug].astype(int))
        joblib.dump(
            {"model": model, "features": features, "antibiotic": drug,
             "dataset": dataset, "feature_set": DEPLOYED_FEATURE_SET[drug],
             "n_train": len(fit_ids),
             "resistant_rate": round(float(y.loc[fit_ids, drug].mean()), 3)},
            model_dir / f"{drug}.joblib",
        )
        n_test = len(labelled.intersection(test_ids))
        print(f"  {drug:<32} train {len(fit_ids):>5}  held-out {n_test:>4}  "
              f"{len(features):>4} features")

    # "X" is the reference set the confidence check compares an uploaded isolate
    # against, so it holds training isolates only. With every isolate in it, a
    # held-out isolate matched itself and was reported as having a similar
    # isolate in training.
    joblib.dump(
        {"X": X.loc[train_ids], "genes": genes, "groups": groups,
         "X_all": X, "y_all": y,
         "train_isolates": list(train_ids), "test_isolates": list(test_ids),
         "split": {"test_size": test_size, "seed": seed,
                   "grouped_on": "SNP cluster"}},
        model_dir / "training_data.joblib",
    )
    print(f"  split: {len(train_ids)} train / {len(test_ids)} held-out "
          f"(grouped on SNP cluster, seed {seed})\n")


def train_all(model_root: Path = MODEL_DIR, **kwargs) -> None:
    """Train every dataset in the registry against one shared feature space."""
    genes = shared_gene_list()
    for dataset in DATASETS:
        train_and_save(dataset, model_root, genes=genes, **kwargs)


def load_model(drug: str, dataset: str = DEFAULT_DATASET,
               model_root: Path = MODEL_DIR) -> dict:
    """Load one saved model bundle for one dataset."""
    return joblib.load(model_root / dataset / f"{drug}.joblib")


def load_training_data(dataset: str = DEFAULT_DATASET,
                       model_root: Path = MODEL_DIR) -> dict:
    """Load a dataset's stored matrices: the training reference set used by the
    confidence check, the full matrix and labels, and the held-out isolate list.
    """
    return joblib.load(model_root / dataset / "training_data.joblib")


def available_datasets(model_root: Path = MODEL_DIR) -> list[str]:
    """Datasets that have been trained and can be offered in the interface."""
    return [name for name in DATASETS
            if (model_root / name / "training_data.joblib").exists()]
