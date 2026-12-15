#!/usr/bin/env bash
# Break the cantilever pipeline on purpose, one change at a time.
# Needs the sim-env environment active and ~/cae/beam_cantilever.step (from beam_geom.py).
set -u
SRC=~/gear-contact-fea/01-cantilever-validation/beam_sim.py
STEP=~/cae/beam_cantilever.step
WORK=~/cae/breaks
mkdir -p "$WORK" && cd "$WORK" && cp "$STEP" .

make() {  # name, sed expression that introduces the error
  sed -e "s/^JOB = \"beam\"/JOB = \"beam_$1\"/" -e "$2" "$SRC" > "break_$1.py"
}
make units     's/^E, NU, RHO = 210000.0, 0.3, 7.85e-9/E, NU, RHO = 210.0, 0.3, 7.85e-9/'
make nobc      '/BOUNDARY/d'
make coarse    's/^MESH_SIZE = 2.5/MESH_SIZE = 50.0/'
make wrongface 's/f.write(f"TIP, 3,/f.write(f"FIXED, 3,/'
make pernode   's#{-FORCE / len(tip_nodes):#{-FORCE:#'

for v in units nobc coarse wrongface pernode; do
  echo "=== $v: what changed ==="
  diff "$SRC" "break_$v.py" | grep -E '^[<>]' | grep -v 'JOB = '
  echo "--- result ---"
  python "break_$v.py" 2>&1 | tail -n 6
  echo "--- solver messages ---"
  grep -i -E "error|warning|singular|pivot|negative|divergen" "beam_$v.log" 2>/dev/null | head -5
  echo
done
