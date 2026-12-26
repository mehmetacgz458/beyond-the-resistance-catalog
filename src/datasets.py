"""Dataset definitions.

Two datasets, collected and processed independently of one another:

  ncbi  NCBI Pathogen Detection. Gene calls from NCBI's own AMRFinderPlus runs
        over its own assemblies.
  ebi   The EMBL-EBI AMR portal (CABBAGE). Genomes re-assembled by EBI with
        Shovill and re-annotated with their own AMRFinderPlus run.

They share no isolate: an isolate present in both is kept only in `ncbi`. They
share the four antibiotics and the gene naming vocabulary, because both were
called with AMRFinderPlus, so a model fitted to one can be scored on the other
without translating anything.

That independence is what makes the pair worth having. A split of one download
measures how a model handles a different slice of the same collection; two
collections, assembled and annotated by different groups, measure whether it
handles data it was not built around at all.
"""

from pathlib import Path

import pandas as pd

DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "raw"

DATASETS = {
    "ncbi": {
        "label": "NCBI Pathogen Detection",
        "raw": "kpneumoniae_ast_2026-11-22.tsv",
        "select": None,
        "note": "1606 isolates. The download selected isolates with a "
                "meropenem or ciprofloxacin result; the gentamicin and "
                "TMP-SMX results came with them. Gene calls carry a detection "
                "method, and only COMPLETE and POINT calls are kept.",
    },
    "ebi": {
        "label": "EMBL-EBI AMR portal",
        "raw": "kpneumoniae_ebi_2026-12-25.tsv",
        "select": None,
        "note": "4818 isolates held by the EBI AMR portal, none of them in the "
                "NCBI set, each carrying an NCBI lineage label. Only 11% have "
                "no relative in the data, against 56% in the NCBI set.",
    },
}

DEFAULT_DATASET = "ncbi"


def raw_path(name: str) -> Path:
    """Path of the download a dataset is built from."""
    return DATA_DIR / DATASETS[name]["raw"]


def select_rows(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Apply a dataset's row filter, if it has one."""
    select = DATASETS[name]["select"]
    return df if select is None else df.loc[select(df)].reset_index(drop=True)


def model_dir_for(name: str, model_root: Path) -> Path:
    """Where this dataset's models live. One directory per dataset."""
    return model_root / name
