"""Train and persist the production models."""

from pathlib import Path

import joblib
from xgboost import XGBClassifier

from .data import load_dataset
from .rules import find_qrdr_genes, find_pmqr_genes

ANTIBIOTICS = ["meropenem", "ciprofloxacin"]
MODEL_DIR = Path(__file__).resolve().parent.parent / "models"


def feature_set_for(drug: str, genes: list[str]) -> list[str]:
    """Columns the model for this drug is trained on.

    For ciprofloxacin we use only the causal genes (QRDR + PMQR): RQ3 showed
    this subset generalises better across lineages than the full gene set.
    """
    if drug == "ciprofloxacin":
        return find_qrdr_genes(genes) + find_pmqr_genes(genes)
    return list(genes)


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


def train_and_save(raw_path: str, model_dir: Path = MODEL_DIR) -> None:
    """Train one model per antibiotic and store it with its feature list."""
    X, y, groups, genes = load_dataset(raw_path, ANTIBIOTICS)
    model_dir.mkdir(exist_ok=True)

    for drug in ANTIBIOTICS:
        mask = y[drug].notna()
        features = feature_set_for(drug, genes)
        model = make_model().fit(X.loc[mask, features],
                                 y.loc[mask, drug].astype(int))
        joblib.dump(
            {"model": model, "features": features, "antibiotic": drug},
            model_dir / f"{drug}.joblib",
        )
        print(f"{drug:<16} {int(mask.sum())} isolates, {len(features)} features")

    joblib.dump({"X": X, "genes": genes}, model_dir / "training_data.joblib")
    print("training data saved for the confidence check")


def load_model(drug: str, model_dir: Path = MODEL_DIR) -> dict:
    """Load a saved model bundle: {'model', 'features', 'antibiotic'}."""
    return joblib.load(model_dir / f"{drug}.joblib")


def load_training_data(model_dir: Path = MODEL_DIR) -> dict:
    """Load the stored training matrix used for similarity checks."""
    return joblib.load(model_dir / "training_data.joblib")