# 04 - Gear pair contact (pitch point and four other positions)

**Goal:** check the contact pressure and contact width between two meshing involute teeth at the pitch point against Hertz theory, before moving to other positions of the mesh cycle.

**Gears:** two identical spur gears, module 3 mm, 20 teeth, 20 degree pressure angle, steel (E = 210000 MPa, nu = 0.3). Centre distance 60 mm. At the pitch point both flanks have a radius of curvature of r sin(alpha) = 10.261 mm, so R* = 5.130 mm.

## Hand calculation
Hertz line contact with R* = 5.130 mm, E* = E / (2 (1 - nu^2)) = 115385 MPa. For 100 N/mm: b = 0.0752 mm, p0 = 846 MPa (`gear_pair_theory.py` also tabulates other points of the contact path, up to 1142 MPa at its ends for the same load; those positions were not run).

## Model
- One tooth per gear, each with a rim. Gear 2 is the point reflection of gear 1 through the pitch point, which puts the two flanks tangent there.
- 2D plane strain, six-node triangles, frictionless node-to-surface penalty contact (gear 1 flank as slave, gear 2 flank as master).
- Gear 2's rim is fixed. Gear 1's rim is rotated rigidly so that the pitch radius moves 0.004 mm into the other tooth; the load (about 64 N/mm) is a result, not an input. Hertz is recomputed for the measured force.
- Contact pressure = normal stress on gear 2's flank, averaged between neighbouring nodes. Mesh refined in a 0.15 mm disc around the pitch point.

## Checks that passed on every run
Reactions on the two rims are equal and opposite; the contact force acts at 20.0 degrees from the common tangent (the line of action); the integral of the pressure matches the contact force within 1.1 % (within 0.6 % at K = 1e8).

## Results (peak pressure error against Hertz for the measured load)
| Element size | Nodes | K = 1e7 MPa/mm | K = 1e8 MPa/mm | K = 1e9 MPa/mm |
|---|---|---|---|---|
| 0.02 mm | 11,536 | -4.56 % | +0.58 % | +1.55 % |
| 0.01 mm | 16,848 | -4.80 % | +0.61 % | +1.54 % |
| 0.005 mm | 31,608 | -5.63 % | +0.25 % | +1.85 % |
| 0.0025 mm | 79,456 | -4.65 % | +0.43 % | +2.75 % |

Contact half-width (Hertz 0.0605 mm for K = 1e8):

| Element size | K = 1e7 | K = 1e8 | K = 1e9 |
|---|---|---|---|
| 0.02 mm | 0.0636 | 0.0586 | 0.0586 |
| 0.01 mm | 0.0643 | 0.0593 | 0.0593 |
| 0.005 mm | 0.0644 | 0.0595 | 0.0595 |
| 0.0025 mm | 0.0653 | 0.0603 | 0.0597 |

![K = 1e7: wider, lower pressure than Hertz](pair_5um_40_pressure.png)
![K = 1e8: close to Hertz](pair_5um_40_k8_pressure.png)

## Findings
- With the first penalty stiffness (K = 1e7 MPa/mm) the peak pressure was 4.6 to 5.8 % low and the contact width grew away from Hertz as the mesh was refined, so the model did not converge to theory.
- Cause: the penalty let the surfaces overlap by about p0 / K = 7e-5 mm, about 19 % of the 3.5e-4 mm gap between the flanks at the edge of the contact. In the wider contact of project 2 the same ratio was about 6 %. Raising K to 1e8 brought the peak within 0.25 to 0.61 % of Hertz on all four meshes, with the width converging to 0.0603 mm against 0.0605 mm.
- A stiffer penalty is not better: at K = 1e9 the peak creeps upward with refinement (+1.5 % to +2.75 %), cause not investigated.
- Remaining penalty sensitivity: K = 1e8 and K = 1e9 differ by 2.4 % at the finest mesh, so the agreement with Hertz should be quoted as within about 3 % over K = 1e8 to 1e9, not as a sub-1 % match.

## Limits
Five positions along the contact path (see the positions section), one load level per position, frictionless, plane strain, one tooth pair carrying the whole load (a real spur pair shares load between two pairs for part of the cycle). Penalty stiffness not tied to element size. Pressure read from nodal stresses on the master side and averaged between neighbours.

## Problems found along the way
1. First hypothesis for the 5 % deficit: the flank splines might be too flat at the pitch point (they end there). Tested by measuring the spline curvature (`check_flank_curvature.py`): within 0.5 to 0.8 % of the exact 0.09746 per mm even with 14 points. Ruled out.
2. Second hypothesis, the penalty stiffness: confirmed by the sweep (`penalty_sweep.txt`) and the convergence study (`convergence.txt`, `convergence_k.txt`).
3. Lesson: with a fixed K, finer meshes made the contact relatively softer, so the error looked like a mesh effect while it was a setting problem; checking against Hertz at several element sizes exposed it.

## Other positions along the contact path
At a different position the contact point moves along the line of action; gear 1's flank has radius of curvature rho1 there and gear 2's has rho2 = 20.521 - rho1 (`gear_pair_pos.py`). The script asserts that both flanks pass through the contact point, and the pitch-point case reproduces the earlier model exactly. K = 1e8 MPa/mm, 0.005 mm elements at the contact, flank splines through 120 and 100 points.

| rho1 / rho2 (mm) | R* (mm) | Contact force | FEA p0 (MPa) | Hertz p0 (MPa) | Error | b FEA / Hertz (mm) |
|---|---|---|---|---|---|---|
| 4.000 / 16.521 | 3.220 | 45.7 N/mm | 733.7 | 722.3 | +1.58 % | 0.0398 / 0.0403 |
| 6.000 / 14.521 | 4.246 | 55.3 | 701.0 | 691.5 | +1.38 % | 0.0508 / 0.0509 |
| 10.261 / 10.261 | 5.130 | 64.7 | 676.7 | 680.7 | -0.58 % | 0.0595 / 0.0605 |
| 14.521 / 6.000 | 4.246 | 55.3 | 687.1 | 691.4 | -0.62 % | 0.0499 / 0.0509 |
| 16.521 / 4.000 | 3.220 | 45.7 | 716.6 | 722.1 | -0.75 % | 0.0397 / 0.0403 |

The rim rotation is fixed, so the force differs between positions; Hertz is recomputed from each measured force. In every run the pressure integral matches the contact force within 1.1 % and the force acts at 20.0 to 20.03 degrees from the tangent.

![Pressure at rho1 = 4.0 mm](pos_r400_5um_k8_pressure.png)

### Penalty check at rho1 = 4.0 mm
| K (MPa/mm) | Peak error | b FEA / Hertz (mm) |
|---|---|---|
| 1e7 | -5.47 % | 0.0447 / 0.0401 |
| 1e8 | +1.58 % | 0.0398 / 0.0403 |
| 1e9 | +2.26 % | 0.0385 / 0.0403 |

### Findings
- All five positions agree with Hertz within -0.75 % to +1.58 %. Mirror positions (same R*, gear roles swapped) differ from each other by about 2 points; a slave/master effect of the node-to-surface contact is a possible cause and was not tested.
- With the first, coarser flank splines (14 and 12 points per flank) the peak pressure was 8 to 10 % high where either gear touched at rho = 4 mm (and about 3.5 % high at rho = 6 mm). A curvature check (`check_curvature_positions.py`) showed the coarse splines were 11.4 % off in curvature at rho = 4 mm and 4.9 % at rho = 6 mm, against 0.3 % or less with 100 points. Refining the mesh did not help (+8.15 %, +10.38 %, +8.90 % at 0.01, 0.005, 0.0025 mm). The mechanism by which the coarse spline raised the pressure was not identified.
- The soft penalty (K = 1e7) widens the patch at the narrow positions, as in the pitch-point study; at rho1 = 4.0 it gave -5.5 % with the patch 11 % too wide. (An earlier coarse-spline run happened to give -0.5 % at K = 1e7 because the two errors cancelled.)
- The pitch-point convergence study above used the coarser splines; with dense splines the pitch point gives -0.58 % at 0.005 mm instead of +0.25 %.

## Pitch-point convergence with the dense flank splines (K = 1e8)
The convergence tables earlier in this README were run with 14 and 12-point flank splines. Rerun with 120 and 100 points (`convergence_dense.txt`), contact force 64.7 N/mm, Hertz p0 = 680.7 MPa, b = 0.0605 mm:

| Element size | Nodes | Pair-averaged p0 (MPa) | Error vs Hertz | b (mm) | Pressure integral vs force |
|---|---|---|---|---|---|
| 0.02 mm | 11,532 | 680.5 | -0.04 % | 0.0586 | +0.00 % |
| 0.01 mm | 16,840 | 678.9 | -0.26 % | 0.0593 | +0.05 % |
| 0.005 mm | 31,596 | 675.7 | -0.73 % | 0.0595 | +0.26 % |
| 0.0025 mm | 79,472 | 676.3 | -0.65 % | 0.0603 | +0.55 % |

The peak changes by 0.09 % between the two finest meshes and the width converges to Hertz. These numbers supersede the K = 1e8 column of the earlier table (which differs by about 1 point because of the coarser splines); the K = 1e7 and K = 1e9 columns above were not rerun with the dense splines. The plot files named `pair_*_k8_pressure.png` now show the dense-spline runs.
