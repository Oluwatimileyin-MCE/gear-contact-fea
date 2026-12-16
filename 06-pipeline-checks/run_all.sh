#!/usr/bin/env bash
# Run the intact pipeline and the five deliberate breaks; keep the full output of each.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=~/cae/pipeline
mkdir -p "$WORK" && cd "$WORK" && cp ~/cae/beam_cantilever.step .
for v in none units nobc coarse wrongface pernode density; do
  BREAK=$v python "$HERE/beam_pipeline.py" > "out_$v.txt" 2>&1
  cp "out_$v.txt" "$HERE/results_$v.txt"
  echo "=== BREAK=$v ==="
  grep -E "^FAIL|checks failed|Error|Traceback" "out_$v.txt"
done
