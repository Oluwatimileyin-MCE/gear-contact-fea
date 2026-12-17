# gear-contact-fea

FEA of machine parts in contact and motion (gears, cams, bearings) with open-source tools: build123d, Gmsh, CalculiX and ParaView. Every simulation is checked against a hand calculation first.

Pipeline: build123d (CAD in Python) -> STEP -> Gmsh (mesh) -> CalculiX (solve) -> results -> automated checks.

| Project | Status |
|---|---|
| `common/` parametric part library (five parts, volume-checked) | done |
| `01-cantilever-validation/` | done |
| `02-hertz-cylinders/` line contact vs Hertz theory | done |
| `03-gear-tooth-bending/` root stress vs Lewis | done |
| `04-gear-pair-contact/` gear pair contact at five positions of the mesh cycle vs Hertz | done |
| `05-failure-log/` failures hit while building the projects, plus planned deliberate breaks | in progress |
| `06-pipeline-checks/` automated sanity checks that catch the deliberate failures | done |

Setup: Ubuntu (WSL), `sudo apt install calculix-ccx`, Python 3.12 environments from `requirements-cad.txt` and `requirements-sim.txt`, then `tools/patch_ccx2paraview.sh`.
