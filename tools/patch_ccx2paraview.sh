#!/usr/bin/env bash
# ccx2paraview crashes sorting complex eigenvalues of symmetric stress tensors.
# eigvalsh is the symmetric solver and always returns real values.
set -e
F=$(python -c "import ccx2paraview.common as c; print(c.__file__)")
cp "$F" "$F.bak"
sed -i 's/np\.linalg\.eigvals(/np.linalg.eigvalsh(/' "$F"
echo "patched $F"
