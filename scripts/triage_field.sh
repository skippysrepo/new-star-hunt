#!/bin/bash
# Usage: triage_field.sh <workdir> <python>
# For every scanned field in <workdir>/out (fFFFFFF.csv from ztf_scan_fields.sh): run the novelty gate
# (Gaia DR4 + 15 catalogues + SIMBAD), then the cross-field / cross-band consistency gate on the novel
# candidates. Writes <workdir>/nov/fFFFFFF.csv, <workdir>/vet/fFFFFFF/consistency.csv and
# <workdir>/survivors.csv (candidates whose eclipse reappears in an independent field or band).
# Dense fields: above PRERANK_ABOVE novel candidates, only the top PRERANK_FRAC by prerank go to IRSA.
W=$1; PY=${2:-python3}; S=$(cd "$(dirname "$0")" && pwd)
PRERANK_ABOVE=${PRERANK_ABOVE:-1000}; PRERANK_FRAC=${PRERANK_FRAC:-0.3}
cd "$W" || exit 1
mkdir -p nov vet raw/ztf_vet
for csv in out/f*.csv; do
  [ -s "$csv" ] || continue
  F=$(basename "$csv" .csv)
  [ -s nov/$F.csv ] || $PY $S/ztf_cand_novelty.py "$csv" nov/$F.csv --min-score 15 --workers 8 > nov/$F.log 2>&1
  if [ -s nov/$F.csv ] && [ ! -s vet/$F/consistency.csv ]; then
    NN=$($PY -c "import pandas as pd; print(int(pd.read_csv('nov/$F.csv').novel_targeted.fillna(False).astype(bool).sum()))" 2>/dev/null || echo 0)
    FR=1; [ "$NN" -gt "$PRERANK_ABOVE" ] && FR=$PRERANK_FRAC
    $PY $S/ztf_vet_plot.py nov/$F.csv vet/$F --only-novel --top 100000 --plots 0 --workers 16 --prerank-frac $FR --cache raw/ztf_vet > vet/$F.log 2>&1
  fi
done
$PY - <<'PYEOF'
import glob, pandas as pd
parts = []
for c in glob.glob("vet/f*/consistency.csv"):
    F = c.split("/")[1]; s = pd.read_csv(c)
    if not len(s) or "status" not in s: continue
    parts.append(pd.read_csv(f"nov/{F}.csv").merge(s, on="objectid").assign(field_file=F))
if parts:
    out = pd.concat(parts).sort_values("score", ascending=False)
    out[out.status == "consistent"].to_csv("survivors.csv", index=False)
    out[out.status.isin(["uninformative", "fetch_failed"])].to_csv("uninformative.csv", index=False)
    print("vetted:", out.status.value_counts().to_dict(), "-> survivors.csv")
PYEOF
