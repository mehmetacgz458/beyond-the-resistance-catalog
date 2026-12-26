"""Data loading and feature building for the AMR prediction project."""

from collections import Counter

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit


def load_raw_data(file_path: str) -> pd.DataFrame:
    """Load the NCBI isolate table and drop duplicate BioSamples."""
    df = pd.read_csv(file_path, sep="\t")
    df = (df.sort_values("Create date")
            .drop_duplicates(subset="BioSample", keep="last")
            .reset_index(drop=True))
    return df


def parse_pairs(cell: str) -> dict[str, str]:
    """Parse a cell containing key=value pairs separated by commas."""
    pairs = {}
    for part in str(cell).split(","):
        if "=" in part:
            key, value = part.rsplit("=", 1)
            pairs[key.strip()] = value.strip()
    return pairs


def extract_genes(cell: str, valid_categories=("COMPLETE", "POINT")) -> set[str]:
    """Extract gene names whose detection category is valid."""
    genes = set()
    for gene, category in parse_pairs(cell).items():
        if category in valid_categories:
            genes.add(gene)
    return genes


def select_genes(df: pd.DataFrame,
                 min_isolates: int = 10,
                 valid_categories=("COMPLETE", "POINT")) -> list[str]:
    """Return the sorted list of genes found in at least min_isolates isolates."""
    counts = Counter()
    for cell in df["AMR genotypes"]:
        counts.update(extract_genes(cell, valid_categories))
    return sorted(gene for gene, n in counts.items() if n >= min_isolates)


def build_feature_matrix(df: pd.DataFrame,
                         genes: list[str],
                         valid_categories=("COMPLETE", "POINT")) -> pd.DataFrame:
    """Build a binary gene presence matrix (rows: isolates, columns: genes)."""
    rows = []
    for cell in df["AMR genotypes"]:
        found = extract_genes(cell, valid_categories)
        rows.append([1 if gene in found else 0 for gene in genes])
    return pd.DataFrame(rows, columns=genes, index=df["BioSample"])


def build_labels(df: pd.DataFrame, antibiotics: list[str]) -> pd.DataFrame:
    """Build R/S labels: 1 = resistant, 0 = susceptible, NaN = unusable."""
    parsed = df["AST phenotypes"].apply(parse_pairs)
    labels = pd.DataFrame(index=df["BioSample"])
    for drug in antibiotics:
        labels[drug] = [{"R": 1, "S": 0}.get(p.get(drug)) for p in parsed]
    return labels


def build_groups(df: pd.DataFrame) -> pd.Series:
    """Lineage groups. Isolates with no SNP cluster become their own group."""
    singletons = pd.Series([f"singleton_{i}" for i in df.index], index=df.index)
    groups = df["SNP cluster"].fillna(singletons)
    groups.index = df["BioSample"]
    groups.name = "group"
    return groups


def grouped_split(groups: pd.Series, test_size: float = 0.2,
                  seed: int = 0) -> tuple[pd.Index, pd.Index]:
    """Hold out whole lineages rather than random isolates.

    A random split puts near-identical isolates on both sides, so the held-out
    score measures memorisation as much as prediction - the effect this project
    exists to quantify. Splitting on SNP cluster keeps every relative of a
    held-out isolate held out with it, which is the only way the score
    estimates performance on a lineage the model has genuinely not seen.

    The seed is fixed, not chosen: it was set before any model was scored, so
    the held-out set cannot have been picked to flatter a result.
    """
    splitter = GroupShuffleSplit(n_splits=1, test_size=test_size,
                                 random_state=seed)
    positions = np.arange(len(groups))
    train_pos, test_pos = next(splitter.split(positions,
                                              groups=groups.to_numpy()))
    return groups.index[train_pos], groups.index[test_pos]


def load_dataset(path: str, antibiotics: list[str], min_isolates: int = 10,
                 select=None, genes: list[str] | None = None):
    """Load the raw table and return (X, y, groups, genes).

    `select` carves out a subset of the rows (see datasets.py). `genes`
    overrides the frequency filter: every dataset is given one shared gene
    list so that all models are built in the same feature space. Letting each
    dataset run its own
    >=10-isolate filter would give them different columns, and a difference
    between two datasets' scores would then partly measure a difference in their
    feature sets rather than in their isolates.
    """
    df = load_raw_data(path)
    if select is not None:
        df = df.loc[select(df)].reset_index(drop=True)
    if genes is None:
        genes = select_genes(df, min_isolates)
    X = build_feature_matrix(df, genes)
    y = build_labels(df, antibiotics)
    groups = build_groups(df)
    return X, y, groups, genes
