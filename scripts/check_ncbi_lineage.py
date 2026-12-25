"""Find the SNP cluster assignments for Klebsiella pneumoniae on NCBI's FTP.

The Isolates Browser groups K. pneumoniae under the organism group
"Klebsiella" (PDG000000012), not under a species-specific directory. This
script locates that group, lists what the release publishes, and reports which
file carries the per-isolate SNP cluster so we can join it to the EBI dataset.

Downloads a few megabytes at most and writes nothing.
"""

import re
import sys
import time
import urllib.request

BASE = "https://ftp.ncbi.nlm.nih.gov/pathogen/Results"
PROBE = 2 * 1024 * 1024


def listing(url):
    with urllib.request.urlopen(url, timeout=90) as response:
        html = response.read().decode("utf-8", "replace")
    names = re.findall(r'href="([^"?][^"]*)"', html)
    return [n for n in names if not n.startswith(("/", "http"))]


def head_size(url):
    try:
        request = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(request, timeout=60) as response:
            return int(response.headers.get("Content-Length", 0))
    except Exception:
        return 0


def slice_of(url, nbytes=PROBE):
    request = urllib.request.Request(url, headers={"Range": f"bytes=0-{nbytes - 1}"})
    start = time.time()
    with urllib.request.urlopen(request, timeout=240) as response:
        data = response.read()
    return data, time.time() - start


# --- 1. the organism group ------------------------------------------------

groups = [n.rstrip("/") for n in listing(BASE + "/")
          if n.lower().startswith("klebsiella")]
print("Klebsiella organism groups on the FTP site:")
for name in groups:
    print(f"  {name}")

GROUP = "Klebsiella"          # K. pneumoniae lives in the genus-level group
if GROUP not in groups:
    sys.exit(f"\n'{GROUP}' not found. Pick one of the above and tell Claude.")

release = sorted(n.rstrip("/") for n in listing(f"{BASE}/{GROUP}/")
                 if n.startswith("latest_"))[-1]
print(f"\nUsing: {GROUP}/{release}")

# --- 2. what the release publishes ---------------------------------------

print(f"\nContents of {GROUP}/{release}/:")
for name in listing(f"{BASE}/{GROUP}/{release}/"):
    print(f"  {name}")

for folder in ("Metadata", "Clusters"):
    url = f"{BASE}/{GROUP}/{release}/{folder}/"
    try:
        names = listing(url)
    except Exception as error:
        print(f"\n{folder}/ : not available ({error})")
        continue
    print(f"\n{folder}/ :")
    for name in names[:20]:
        size = head_size(url + name)
        print(f"  {name:<55}{size / 1e6:>8.1f} MB" if size else f"  {name}")

# --- 3. the metadata header ----------------------------------------------

meta_url = f"{BASE}/{GROUP}/{release}/Metadata/"
files = [n for n in listing(meta_url) if n.endswith(".tsv")]
if not files:
    sys.exit(f"\nNo .tsv in {meta_url}")
target = sorted(files)[-1]
url = meta_url + target
total = head_size(url)

print(f"\n{'=' * 72}\nMetadata file: {target}")
print(f"Size: {total / 1e6:.1f} MB" if total else "Size: not reported")

chunk, elapsed = slice_of(url)
rate = len(chunk) / max(elapsed, 0.001)
print(f"Rate: {rate / 1e6:.2f} MB/s  ->  whole file in "
      f"{total / rate / 60:.1f} min" if total else f"Rate: {rate / 1e6:.2f} MB/s")

text = chunk.decode("utf-8", "replace")
header = text.split("\n", 1)[0].split("\t")
print(f"\nAll {len(header)} columns:")
for index in range(0, len(header), 4):
    print("  " + "".join(f"{c:<28}" for c in header[index:index + 4]))

cluster_cols = [c for c in header
                if any(k in c.lower() for k in ("erd", "cluster", "pds", "snp"))]
print(f"\nSNP-cluster columns: {cluster_cols or 'NONE in the header'}")

# --- 4. is K. pneumoniae actually in here? -------------------------------

lines = text.split("\n")[1:-1]
if "scientific_name" in header:
    idx = header.index("scientific_name")
    names = [ln.split("\t")[idx] for ln in lines if ln.count("\t") >= idx]
    from collections import Counter
    print(f"\nSpecies in the first {len(lines)} rows:")
    for name, count in Counter(names).most_common(6):
        print(f"  {name:<40}{count:>6}")
    rows_est = int(len(lines) * total / len(chunk)) if total else 0
    print(f"\nWhole file: roughly {rows_est:,} isolates")
