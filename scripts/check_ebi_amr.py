"""Reconnaissance on the EMBL-EBI AMR portal as a second K. pneumoniae dataset.

Answers three questions before any work is committed to it:
  1. How many K. pneumoniae isolates does it hold, and for which antibiotics?
  2. How many of those isolates are already in our NCBI download?
  3. Are its gene symbols the same vocabulary as ours (AMRFinderPlus)?

Reads the parquet files over HTTPS without downloading them. Nothing is
written to disk.
"""

import sys
from pathlib import Path

try:
    import duckdb
except ImportError:
    sys.exit("duckdb is missing. Run:  pip install duckdb")

RELEASE = "2025-11"
BASE = f"https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/{RELEASE}"
PHENOTYPE = f"{BASE}/phenotype.parquet"
GENOTYPE = f"{BASE}/genotype.parquet"

OUR_DRUGS = ["meropenem", "ciprofloxacin", "gentamicin",
             "trimethoprim-sulfamethoxazole"]

ROOT = Path(__file__).resolve().parent.parent
RAW = next((ROOT / "data" / "raw").glob("kpneumoniae_ast_*.tsv"), None)

con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")


def show(title, sql, params=None):
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")
    try:
        print(con.execute(sql, params or []).df().to_string(index=False))
    except Exception as error:
        print(f"FAILED: {error}")


print(f"Release: {RELEASE}")
print("Reading over HTTPS - the first query may take a minute.")

show("1. Vocabulary of resistance_phenotype",
     f"""SELECT resistance_phenotype, count(*) AS rows
         FROM read_parquet('{PHENOTYPE}')
         GROUP BY 1 ORDER BY rows DESC LIMIT 12""")

show("2. Species coverage (top 12)",
     f"""SELECT species, count(DISTINCT BioSample_ID) AS isolates
         FROM read_parquet('{PHENOTYPE}')
         GROUP BY 1 ORDER BY isolates DESC LIMIT 12""")

show("3. K. pneumoniae: isolates per antibiotic",
     f"""SELECT antibiotic_name,
                count(DISTINCT BioSample_ID) AS isolates,
                count(DISTINCT CASE WHEN lower(resistance_phenotype) LIKE 'resistant%'
                                    THEN BioSample_ID END) AS resistant
         FROM read_parquet('{PHENOTYPE}')
         WHERE species = 'Klebsiella pneumoniae'
         GROUP BY 1 HAVING isolates >= 100
         ORDER BY isolates DESC LIMIT 25""")

# --- overlap with our download -------------------------------------------

if RAW is None:
    print("\nNo data/raw/kpneumoniae_ast_*.tsv found - skipping the overlap check.")
else:
    import csv
    csv.field_size_limit(10 ** 7)
    with open(RAW, encoding="utf-8", newline="") as handle:
        ours = {row["BioSample"].strip()
                for row in csv.DictReader(handle, delimiter="\t")
                if row.get("BioSample")}
    print(f"\nOur download: {len(ours)} BioSamples ({RAW.name})")

    con.execute("CREATE TABLE ours (BioSample_ID VARCHAR)")
    con.executemany("INSERT INTO ours VALUES (?)", [(b,) for b in sorted(ours)])

    show("4. Overlap between the EBI portal and our download",
         f"""WITH ebi AS (
                 SELECT DISTINCT BioSample_ID
                 FROM read_parquet('{PHENOTYPE}')
                 WHERE species = 'Klebsiella pneumoniae')
             SELECT (SELECT count(*) FROM ebi)                         AS ebi_isolates,
                    (SELECT count(*) FROM ours)                        AS our_isolates,
                    (SELECT count(*) FROM ebi SEMI JOIN ours USING (BioSample_ID))
                                                                       AS in_both,
                    (SELECT count(*) FROM ebi ANTI JOIN ours USING (BioSample_ID))
                                                                       AS ebi_only""")

    show("5. EBI isolates NOT in our download, per antibiotic",
         f"""WITH new_ones AS (
                 SELECT p.BioSample_ID, p.antibiotic_name, p.resistance_phenotype
                 FROM read_parquet('{PHENOTYPE}') p
                 ANTI JOIN ours o ON p.BioSample_ID = o.BioSample_ID
                 WHERE p.species = 'Klebsiella pneumoniae')
             SELECT antibiotic_name,
                    count(DISTINCT BioSample_ID) AS isolates,
                    count(DISTINCT CASE WHEN lower(resistance_phenotype) LIKE 'resistant%'
                                        THEN BioSample_ID END) AS resistant
             FROM new_ones
             GROUP BY 1 HAVING isolates >= 50
             ORDER BY isolates DESC LIMIT 25""")

# --- gene vocabulary ------------------------------------------------------

show("6. Gene symbols - do they match our vocabulary?",
     f"""SELECT amr_element_symbol, count(DISTINCT BioSample_ID) AS isolates
         FROM read_parquet('{GENOTYPE}')
         WHERE species = 'Klebsiella pneumoniae' AND element_type = 'AMR'
         GROUP BY 1 ORDER BY isolates DESC LIMIT 25""")

print("\nDone.")
