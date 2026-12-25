"""Build dataset B: EBI AMR portal isolates in this project's own TSV format.

Keeps the isolates that are (a) K. pneumoniae in the EBI portal, (b) absent
from our NCBI download, and (c) carry an NCBI SNP cluster, so the same
lineage-grouped evaluation applies to both datasets.

The remote parquet scans are long enough that a dropped connection is likely,
so each step is materialised into a local database file and skipped on a
re-run. Running this again after a failure resumes where it stopped.

The output has the column names load_raw_data() expects, so nothing in the
pipeline needs to know where the data came from.
"""

import csv
import sys
import time
from collections import Counter
from pathlib import Path

try:
    import duckdb
except ImportError:
    sys.exit("duckdb is missing. Run:  pip install duckdb")

RELEASE = "2025-11"
BASE = f"https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/{RELEASE}"
PHENOTYPE, GENOTYPE = f"{BASE}/phenotype.parquet", f"{BASE}/genotype.parquet"

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
CACHE = RAW / "ebi_cache.duckdb"
CLUSTERS = RAW / "ncbi_klebsiella_clusters.tsv"
OURS = next(RAW.glob("kpneumoniae_ast_*.tsv"), None)
OUT = RAW / "kpneumoniae_ebi_2026-12-25.tsv"

# EBI phenotype vocabulary -> the letters this project's loader understands.
# Only R and S become labels; everything else is treated as missing, which is
# the same decision the NCBI dataset gets.
CALL = {"resistant": "R", "susceptible": "S", "intermediate": "I",
        "non-susceptible": "NS", "susceptible-dose dependent": "SDD"}

csv.field_size_limit(10 ** 7)
if not CLUSTERS.exists():
    sys.exit(f"{CLUSTERS} missing. Run scripts/fetch_lineages.py first.")

RAW.mkdir(parents=True, exist_ok=True)
con = duckdb.connect(str(CACHE))
con.execute("INSTALL httpfs; LOAD httpfs;")
for setting, value in (("http_retries", "8"), ("http_retry_backoff", "4"),
                       ("http_timeout", "300000"), ("http_keep_alive", "false")):
    try:
        con.execute(f"SET {setting}={value}")
    except Exception:
        pass            # older duckdb builds do not have every setting


def have(table):
    return con.execute(
        "SELECT count(*) FROM duckdb_tables() WHERE table_name = ?",
        [table]).fetchone()[0] > 0


def step(table, sql, attempts=4):
    """Materialise one table, once, retrying a dropped connection."""
    if have(table):
        n = con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        print(f"  {table}: already cached ({n:,} rows)")
        return
    for attempt in range(1, attempts + 1):
        try:
            print(f"  {table}: building (attempt {attempt}) ...", end=" ", flush=True)
            start = time.time()
            con.execute(f"CREATE OR REPLACE TABLE {table} AS {sql}")
            n = con.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
            print(f"{n:,} rows in {time.time() - start:.0f}s")
            return
        except Exception as error:
            print(f"failed ({str(error).splitlines()[0][:70]})")
            con.execute(f"DROP TABLE IF EXISTS {table}")
            if attempt == attempts:
                sys.exit(f"\n{table} kept failing. Run the script again - "
                         "finished steps are cached.")
            time.sleep(10 * attempt)


print(f"Cache: {CACHE.relative_to(ROOT)}\n")

# --- local inputs ---------------------------------------------------------

print("Local inputs:")
if not have("clusters"):
    con.execute(f"""CREATE TABLE clusters AS
        SELECT "BioSample" AS biosample, "SNP cluster" AS pds
        FROM read_csv('{CLUSTERS.as_posix()}', delim='\t', header=true)""")
print(f"  clusters: {con.execute('SELECT count(*) FROM clusters').fetchone()[0]:,}")

if not have("ours"):
    ours = set()
    if OURS:
        with open(OURS, encoding="utf-8", newline="") as handle:
            ours = {r["BioSample"].strip()
                    for r in csv.DictReader(handle, delimiter="\t")
                    if r.get("BioSample")}
    con.execute("CREATE TABLE ours (biosample VARCHAR)")
    if ours:
        con.executemany("INSERT INTO ours VALUES (?)", [(b,) for b in sorted(ours)])
print(f"  ours: {con.execute('SELECT count(*) FROM ours').fetchone()[0]:,}")

# --- remote pulls ---------------------------------------------------------

print("\nRemote steps (each is cached once it succeeds):")

step("ebi_phen", f"""
    SELECT BioSample_ID AS biosample, antibiotic_name AS drug,
           lower(resistance_phenotype) AS call, collection_year AS year,
           country
    FROM read_parquet('{PHENOTYPE}')
    WHERE species = 'Klebsiella pneumoniae'""")

step("keep", """
    SELECT DISTINCT p.biosample, c.pds
    FROM ebi_phen p
    JOIN clusters c ON c.biosample = p.biosample
    ANTI JOIN ours o ON o.biosample = p.biosample""")

step("ebi_geno", f"""
    SELECT g.BioSample_ID AS biosample, g.amr_element_symbol AS gene
    FROM read_parquet('{GENOTYPE}') g
    SEMI JOIN keep k ON k.biosample = g.BioSample_ID
    WHERE g.element_type = 'AMR' AND g.amr_element_symbol IS NOT NULL""")

# --- assemble -------------------------------------------------------------

print("\nAssembling the table ...")
calls = " ".join(f"WHEN call = '{k}' THEN '{v}'" for k, v in CALL.items())

# EBI publishes no detection-method category, so every AMR element it reports
# is written as COMPLETE. The NCBI dataset drops PARTIAL and HMM calls; that
# filter cannot be applied here, and the difference goes in the report.
rows = con.execute(f"""
    WITH phen AS (
        SELECT p.biosample,
               string_agg(DISTINCT p.drug || '=' ||
                          (CASE {calls} ELSE 'ND' END), ',') AS ast,
               min(p.year) AS year, any_value(p.country) AS country
        FROM ebi_phen p SEMI JOIN keep k ON k.biosample = p.biosample
        GROUP BY 1),
    geno AS (
        SELECT biosample, string_agg(DISTINCT gene || '=COMPLETE', ',') AS amr
        FROM ebi_geno GROUP BY 1)
    SELECT p.biosample, p.year, p.country, k.pds, p.ast, g.amr
    FROM phen p
    JOIN geno g ON g.biosample = p.biosample
    JOIN keep k ON k.biosample = p.biosample
    ORDER BY p.biosample""").fetchall()

with open(OUT, "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["BioSample", "Create date", "Location", "SNP cluster",
                     "AST phenotypes", "AMR genotypes"])
    for biosample, year, country, pds, ast, amr in rows:
        writer.writerow([biosample,
                         "" if year is None else str(int(year)),
                         country or "", pds or "", ast, amr])

print(f"Wrote {OUT.relative_to(ROOT)}  ({len(rows):,} isolates)")

# --- summary --------------------------------------------------------------

drugs, res, clusters = Counter(), Counter(), Counter()
with open(OUT, encoding="utf-8", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        clusters[row["SNP cluster"]] += 1
        for pair in row["AST phenotypes"].split(","):
            if "=" in pair:
                drug, call = pair.rsplit("=", 1)
                if call in ("R", "S"):
                    drugs[drug] += 1
                    res[drug] += call == "R"

singles = sum(1 for v in clusters.values() if v == 1)
print(f"\n{len(clusters):,} lineages | {singles:,} with one isolate "
      f"({singles / max(len(rows), 1):.0%} of isolates) | "
      f"largest {max(clusters.values(), default=0)}")
print(f"\n{'antibiotic':<34}{'labelled':>10}{'resistant':>11}")
print("-" * 55)
for drug, n in drugs.most_common(12):
    print(f"{drug:<34}{n:>10,}{res[drug] / n:>11.0%}")
