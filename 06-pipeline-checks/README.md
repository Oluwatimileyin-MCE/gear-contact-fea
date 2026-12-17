# 06 - Pipeline checks

**Goal:** make the cantilever pipeline catch its own failures. The failure log (`05`) showed that CalculiX finished normally in all five deliberate breaks and that a self-consistency check passed with a wrong Young's modulus. This project adds independent sanity checks and measures which of them catch which error.

`beam_pipeline.py` builds the mesh (Gmsh), writes the CalculiX deck, solves, and then runs 13 checks that read the deck, the log and the result files, not the script's own variables. Reference values (E, density, yield) come from a separate table, so a wrong input cannot also corrupt its own reference. Errors are introduced one at a time with `BREAK=<name>`; `run_all.sh` runs the intact model and every break (needs `beam_cantilever.step` from project 01 and the sim environment).

## The checks
| # | Check | What it reads |
|---|---|---|
| 1 | Young's modulus matches the library (1 %) | `*ELASTIC` card in the deck |
| 2 | Density matches the library (1 %) | `*DENSITY` card |
| 3 | Mesh volume matches the geometry (1 %) | tetrahedron corners of the mesh |
| 4 | A boundary condition exists | `*BOUNDARY` card |
| 5 | Total load equals the design load (1 %) | `*CLOAD` value x number of nodes in its set |
| 6 | Load not applied on the supports | `*CLOAD` node set against the fixed set |
| 7 | Solver finished, no warnings | "Job finished", return code, `*WARNING` or `*ERROR` lines |
| 8 | Equation count = 3 x (nodes - fixed nodes) | "number of equations" in the log |
| 9 | Reaction at the support balances the load (1 %) | total reaction force in the `.dat` file |
| 10 | Deflection has the sign of the load | tip displacements in the `.dat` file |
| 11 | Displacement below 5 % of the beam length | tip displacements |
| 12 | Deflection within 5 % of theory (library E) | tip displacements, F L^3 / (3 E I) |
| 13 | Max von Mises stress (x >= 10 mm) below yield / 1.5 | `.frd` stresses; yield 250 MPa assumed |

## Results
| Run | Error introduced | Checks failed | Which checks, and what they saw |
|---|---|---|---|
| `none` | nothing | 0 of 13 | |
| `units` | E = 210 instead of 210000 | 3 | modulus (210 vs 210000); displacement size (758 mm); theory (error +99,380 %) |
| `nobc` | boundary condition deleted | 5 | constraint present; equation count (66,951 vs 66,372); reaction ((-8.18, -1.42, -8.51) N vs (0, 0, 100)); displacement size (5.79e9 mm); theory |
| `coarse` | 50 mm mesh instead of 2.5 mm | 0 | none: deflection stays within 5 % of theory |
| `wrongface` | load applied to the fixed nodes | 4 | load not on the supports (shares 193 nodes); reaction (0, 0, 0); deflection direction (uz = 0); theory (-100 %) |
| `pernode` | full 100 N on each of 193 nodes | 5 | total load (19,300 N); reaction (19,300 N); displacement size (146.3 mm); theory; stress (10,945 MPa vs limit 166.7) |
| `density` | 7850 (kg/m3) in a tonne/mm3 deck | 1 | density only |

## Findings
- Every error except the coarse mesh is caught, and most by several independent checks. The density slip is caught by one check only, and no result-based check could see it, because static deflection and stress do not depend on density.
- The stress check missed the wrong modulus and the missing constraint. Likely reasons (not tested): in a statically determinate beam the stress does not depend on E, and rigid-body motion produces no strain. So displacement and reaction checks are needed alongside the stress check.
- With the load on the fixed face the reaction at the support reads (0, 0, 0) instead of balancing the load. The cause was not investigated; the check catches the case regardless.
- The coarse mesh passes all 13 checks: single-run checks cannot detect a mesh-quality problem, and deflection on quadratic tetrahedra is insensitive to it. That needs a convergence study (as in projects 02 and 04), and stress was not examined on the coarse mesh.
- The solver-warning check never fired: CalculiX printed no warnings in any run, including the singular model.

## Limits
Thresholds (1 %, 5 %, yield / 1.5) are my choices, not derived. The checks are specific to this beam (set names, load direction, geometry). Only single faults were tested, no combinations. The matrix measures coverage of the faults I thought of, not of every possible fault.
