import json
import os
import time
from pathlib import Path

import pandas as pd
import requests

API = "https://gnomad.broadinstitute.org/api"

OUTDIR = Path(
    os.environ.get(
        "FUNC_DIR",
        "output/12_functional_annotation",
    )
)
OUTDIR.mkdir(parents=True, exist_ok=True)

VARIANTS = [
    "12-23009356-A-C",
    "12-23011838-C-A",
    "12-23013449-C-A",
    "12-23015217-G-C",
    "12-23030103-T-C",  # rs78334131
    "12-23030918-C-G",  # rs10743448
]

QUERY = """
query GnomadVariant($variantId: String!, $datasetId: DatasetId!) {
  variant(variantId: $variantId, dataset: $datasetId) {
    variant_id
    chrom
    pos
    ref
    alt
    rsids
    exome {
      ac
      an
      ac_hom
      filters
      populations {
        id
        ac
        an
        ac_hom
      }
    }
    genome {
      ac
      an
      ac_hom
      filters
      populations {
        id
        ac
        an
        ac_hom
      }
    }
  }
}
"""

def af(ac, an):
    if ac is None or an in (None, 0):
        return None
    return ac / an

rows = []
raw = {}

for variant_id in VARIANTS:
    print(f"Querying {variant_id}...", flush=True)

    response = requests.post(
        API,
        json={
            "query": QUERY,
            "variables": {
                "variantId": variant_id,
                "datasetId": "gnomad_r4",
            },
        },
        timeout=120,
        headers={"User-Agent": "CAT-PD chr12 manuscript annotation"},
    )

    print("HTTP status:", response.status_code)

    try:
        payload = response.json()
    except Exception:
        print(response.text[:2000])
        continue

    raw[variant_id] = payload

    if response.status_code != 200:
        print("HTTP error:", json.dumps(payload, indent=2)[:3000])
        continue

    if payload.get("errors"):
        print("GraphQL errors:")
        print(json.dumps(payload["errors"], indent=2)[:3000])
        continue

    variant = payload.get("data", {}).get("variant")
    if not variant:
        print("Variant not returned:", variant_id)
        continue

    for source in ("exome", "genome"):
        data = variant.get(source)
        if not data:
            continue

        rows.append({
            "query_variant": variant_id,
            "returned_variant": variant.get("variant_id"),
            "rsids": ",".join(variant.get("rsids") or []),
            "source": source,
            "population": "overall",
            "ac_alt": data.get("ac"),
            "an": data.get("an"),
            "af_alt": af(data.get("ac"), data.get("an")),
            "ac_hom": data.get("ac_hom"),
            "filters": ",".join(data.get("filters") or []),
        })

        for pop in data.get("populations") or []:
            rows.append({
                "query_variant": variant_id,
                "returned_variant": variant.get("variant_id"),
                "rsids": ",".join(variant.get("rsids") or []),
                "source": source,
                "population": pop.get("id"),
                "ac_alt": pop.get("ac"),
                "an": pop.get("an"),
                "af_alt": af(pop.get("ac"), pop.get("an")),
                "ac_hom": pop.get("ac_hom"),
                "filters": ",".join(data.get("filters") or []),
            })

    time.sleep(6)

raw_file = OUTDIR / "gnomad_chr12_six_variants_raw_fixed.json"
with raw_file.open("w") as handle:
    json.dump(raw, handle, indent=2)

df = pd.DataFrame(rows)

long_file = OUTDIR / "gnomad_chr12_six_variants_long_fixed.tsv"
df.to_csv(long_file, sep="\t", index=False)

if not df.empty:
    wide = df.pivot_table(
        index=["query_variant", "source"],
        columns="population",
        values="af_alt",
        aggfunc="first",
    ).reset_index()

    wide_file = OUTDIR / "gnomad_chr12_six_variants_AF_wide_fixed.tsv"
    wide.to_csv(wide_file, sep="\t", index=False)

    print("\n===== RESULTS =====")
    print(wide.to_string(index=False))
    print("\nSaved:", wide_file)
else:
    print("\nNo rows were returned. Inspect:", raw_file)

print("Saved:", long_file)
print("Saved:", raw_file)
