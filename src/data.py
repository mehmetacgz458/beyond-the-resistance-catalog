import pandas as pd



def load_raw_data(file_path: str) -> pd.DataFrame:
    """Load the NCBI isolate table and drop duplicate BioSamples."""
    df = pd.read_csv(file_path,sep="\t")
    df = (df.sort_values("Create date")
        .drop_duplicates(subset="BioSample", keep="last")
        .reset_index(drop=True))
    return df



def parse_pairs(cell: str) -> dict[str, str]:
    """Parse a cell containing key-value pairs separated by commas into a dictionary."""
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