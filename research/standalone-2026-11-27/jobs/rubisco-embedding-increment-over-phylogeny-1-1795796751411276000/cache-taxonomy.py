"""Fetch public UniProt Taxonomy lineage records for the released sequence IDs."""
import json
from urllib.request import urlopen
from urllib.parse import urlencode
from matched import data, read, SOURCE

keys, *_ = data()
metadata = {r["species"]: r for r in read("flamholz_rubisco_wt_meta.csv")}
ids = sorted({int(metadata[k.strip()]["taxon_id"]) for k in keys})
records = []
for start in range(0, len(ids), 30):
    query = " OR ".join(f"id:{i}" for i in ids[start:start + 30])
    suffix = urlencode({"query": query, "size": 100, "format": "json"})
    with urlopen(f"https://rest.uniprot.org/taxonomy/search?{suffix}", timeout=25) as f:
        records.extend(json.load(f)["results"])
assert {r["taxonId"] for r in records} == set(ids), set(ids) - {r["taxonId"] for r in records}
(SOURCE / "taxonomy.json").write_text(json.dumps(records, indent=2) + "\n")
