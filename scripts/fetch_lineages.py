"""Recover SNP cluster labels for the EBI isolates from NCBI's cluster files.

NCBI publishes its Klebsiella SNP clustering as two small tables under
Clusters/. If either keys on BioSample we can give the EBI dataset the lineage
labels its own files lack, and dataset B gets the same lineage-grouped
evaluation as dataset A.

Downloads ~14 MB. Writes data/raw/ncbi_klebsiella_clusters.tsv if the join
works, so it is only fetched once.
"""

import csv
import io
import sys
import time
import urllib.request
from collections import Counter
from pathlib import Path

BASE = ("https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/latest_snps"
        "/Clusters/PDG000000012.2619.reference_target")
FILES = {"all_isolates": f"{BASE}.all_isolates.tsv",
         "cluster_list": f"{BASE}.cluster_list.tsv"}

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "raw" / "ncbi_klebsiella_clusters.tsv"
csv.field_size_limit(10 ** 7)


def fetch(url):
    print(f"  fetching {url.rsplit('/', 1)[-1]} ...", end=" ", flush=True)
    start = time.time()
    with urllib.request.urlopen(url, timeout=600) as response:
        data = response.read()
    print(f"{len(data) / 1e6:.1f} MB in {time.time() - start:.0f}s")
    return data.decode("utf-8", "replace")


tables = {}
print("Downloading NCBI cluster tables:")
for name, url in FILES.items():
    try:
        tables[name] = fetch(url)
    except Exception as error:
        print(f"FAILED: {error}")

for name, text in tables.items():
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    print(f"\n{'=' * 72}\n{name}: {len(rows):,} rows")
    print(f"columns: {list(rows[0]) if rows else 'empty'}")
    for row in rows[:3]:
        print("  " + " | ".join(f"{k}={v}" for k, v in list(row.items())[:6]))

# --- pick the table that keys on BioSample -------------------------------

def key_columns(rows):
    if not rows:
        return None, None
    header = list(rows[0])
    bio = next((c for c in header if "biosample" in c.lower()), None)
    clu = next((c for c in header
                if any(k in c.lower() for k in ("erd_group", "pds", "cluster"))
                and "list" not in c.lower()), None)
    return bio, clu


mapping = {}
for name, text in tables.items():
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    bio, clu = key_columns(rows)
    print(f"\n{name}: biosample column = {bio!r}, cluster column = {clu!r}")
    if bio and clu:
        for row in rows:
            b, c = (row.get(bio) or "").strip(), (row.get(clu) or "").strip()
            if b and c:
                mapping[b] = c
        print(f"  -> {len(mapping):,} BioSample to cluster pairs")

if not mapping:
    sys.exit("\nNeither table keys on BioSample. The 202 MB metadata file would "
             "be needed to map target_acc to BioSample. Tell Claude.")

OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["BioSample", "SNP cluster"])
    writer.writerows(sorted(mapping.items()))
print(f"\nWrote {OUT.relative_to(ROOT)} ({len(mapping):,} rows)")

# --- how much of the EBI dataset does this cover? ------------------------

try:
    import duckdb
except ImportError:
    sys.exit("\nduckdb missing - skipping the EBI coverage check.")

PHENOTYPE = ("https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2025-11"
             "/phenotype.parquet")
print("\nChecking how many EBI K. pneumoniae isolates this covers ...")
con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
ebi = {row[0] for row in con.execute(
    f"""SELECT DISTINCT BioSample_ID FROM read_parquet('{PHENOTYPE}')
        WHERE species = 'Klebsiella pneumoniae'""").fetchall() if row[0]}

ours_path = next((ROOT / "data" / "raw").glob("kpneumoniae_ast_*.tsv"), None)
ours = set()
if ours_path:
    with open(ours_path, encoding="utf-8", newline="") as handle:
        ours = {r["BioSample"].strip() for r in csv.DictReader(handle, delimiter="\t")
                if r.get("BioSample")}

new = ebi - ours
covered = {b for b in new if b in mapping}
clusters = Counter(mapping[b] for b in covered)
singletons = sum(1 for c in clusters.values() if c == 1)

print(f"\n{'=' * 72}")
print(f"EBI K. pneumoniae isolates          {len(ebi):>8,}")
print(f"  of which new to us                {len(new):>8,}")
print(f"  with an NCBI lineage label        {len(covered):>8,}  "
      f"({len(covered) / max(len(new), 1):.0%})")
print(f"  distinct lineages among them      {len(clusters):>8,}")
print(f"  lineages holding one isolate      {singletons:>8,}")
print(f"  largest lineage                   {max(clusters.values(), default=0):>8,}")
