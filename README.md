# gear-contact-fea

FEA of machine parts in contact and motion (gears, cams, bearings) with open-source tools: build123d, Gmsh, CalculiX and ParaView. Every simulation is checked against a hand calculation first.

Pipeline: build123d (CAD in Python) -> STEP -> Gmsh (mesh) -> CalculiX (solve) -> results -> automated checks.

| Project | Status |
|---|---|
| `common/` parametric part library (five parts, volume-checked) | done |
| `01-cantilever-validation/` | done |
| `02-hertz-cylinders/` line contact vs Hertz theory | done |
| `03-gear-tooth-bending/` root stress vs Lewis | done |
| `04-gear-pair-contact/` gear pair contact at the pitch point vs Hertz | done (other positions not yet run) |
| `05-failure-log/` deliberate failures and fixes | planned |

Setup: Ubuntu (WSL), `sudo apt install calculix-ccx`, Python 3.12 environments from `requirements-cad.txt` and `requirements-sim.txt`, then `tools/patch_ccx2paraview.sh`.
