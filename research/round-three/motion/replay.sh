#!/usr/bin/env bash
# Scientific replay, independent of the original trial's synthetic cache or host.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python check.py
case "${1:-}" in
  --fetch) python fetch.py ;;
  --cached) ;;
  *) echo 'Use --cached with the original source cache or --fetch for public retrieval.' >&2; exit 2 ;;
esac
tmp=$(mktemp -d)
export MOTION3_PRIVATE="$tmp/chips" MOTION3_OUT="$tmp/results" MOTION3_REPLAY="$PWD/results/reveal.json"
echo "Writing replay to $tmp"
python experiment.py lock
python experiment.py commit
python experiment.py infer
python experiment.py reveal
python explain.py > "$tmp/repeat.json"
python - <<'PY'
from pathlib import Path
import json, os
tmp=Path(os.environ['MOTION3_OUT'])
def same(a,b,key):
    if a!=b:raise ValueError("Diverged at "+key)
for f,keys in {"lock":["code"],"commit":["data","hidden"],"predictions":["pred"],"reveal":["truth","seed"],"summary":["groups","totals","pairs","paths_per_arm"]}.items():
    left,right=[json.loads((folder/(f+".json")).read_bytes()) for folder in (Path("results"),tmp)]
    if f=="lock" and left["inputs"]!=right["inputs"]:
        print("Different raw input fingerprints, including possible catalogue ticket changes.")
    for k in keys:same(left[k],right[k],f+" "+k)
same(json.loads(Path("decomposition.json").read_bytes()),json.loads((tmp.parent/"repeat.json").read_bytes()),"decomposition")
print("All case arrays, decisions, labels and recovery counts match. Timings can change.")
PY
