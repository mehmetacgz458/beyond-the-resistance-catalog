"""Dataset definitions.

Each dataset is a cohort of isolates trained and evaluated on its own. They
share the same antibiotics so that a model fitted to one cohort can be scored
on another: the resistance rates differ widely between cohorts, so a model that
only learned one cohort's lineage mix will not survive the move.

Cohorts are carved out of one NCBI download rather than downloaded separately,
so the gene calling, the detection categories and the AST source are identical
across them. A difference between two cohorts is then a difference in the
isolates, not in how they were processed.
"""

from pathlib import Path

import pandas as pd

DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "raw"
KLEBSIELLA = "kpneumoniae_ast_2026-11-22.tsv"


def country_of(location) -> str:
    """Country part of an NCBI location string.

    Locations are written as "USA", "USA:Boston" or "USA: California", with the
    separator spaced inconsistently, so the country is the part before the
    first colon.
    """
    if pd.isna(location):
        return ""
    return str(location).split(":")[0].strip()


def _is_usa(df: pd.DataFrame) -> pd.Series:
    return df["Location"].map(country_of).eq("USA")


def _has_country(df: pd.DataFrame) -> pd.Series:
    return df["Location"].map(country_of).ne("")


DATASETS = {
    "global": {
        "label": "K. pneumoniae — all locations",
        "raw": KLEBSIELLA,
        "select": None,
        "note": "Every isolate in the download, including the 229 with no "
                "recorded location.",
    },
    "usa": {
        "label": "K. pneumoniae — USA",
        "raw": KLEBSIELLA,
        "select": _is_usa,
        "note": "Isolates collected in the USA. Lower resistance rates and a "
                "narrower lineage pool than the rest of the download.",
    },
    "non-usa": {
        "label": "K. pneumoniae — outside the USA",
        "raw": KLEBSIELLA,
        "select": lambda df: _has_country(df) & ~_is_usa(df),
        "note": "Isolates collected outside the USA, dominated by Tunisia, "
                "Brazil, Nigeria, Thailand, Viet Nam and Pakistan.",
    },
}

DEFAULT_DATASET = "global"


def raw_path(name: str) -> Path:
    """Path of the download a dataset is carved out of."""
    return DATA_DIR / DATASETS[name]["raw"]


def select_rows(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Apply a dataset's cohort filter to a raw isolate table."""
    select = DATASETS[name]["select"]
    if select is None:
        return df
    return df.loc[select(df)].reset_index(drop=True)


def model_dir_for(name: str, model_root: Path) -> Path:
    """Where this dataset's models live. One directory per dataset."""
    return model_root / name
