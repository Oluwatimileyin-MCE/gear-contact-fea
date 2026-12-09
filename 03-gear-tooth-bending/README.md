# 03 - Gear tooth root bending

**Goal:** check the tooth-bending model against a hand calculation, find where the root stress peaks, and quantify what the Lewis equation leaves out (stress concentration at the fillet).

**Gear:** module 3 mm, 20 teeth, 20 degree pressure angle, full-depth, face width 10 mm. Steel (E = 210000 MPa, nu = 0.3).

**Load:** 1000 N normal to the flank at the tooth tip (worst case), 31.32 degrees from the tooth tangent: tangential 854.3 N, radial 519.8 N.

## Method
1. `gear_tooth_geometry.py` builds one tooth from the involute equations: root circle, root fillet (radius 0.38 m), straight wall, involute flank, tip arc. Checks: tooth thickness on the pitch circle = 4.712 mm = pi m / 2.
2. `tooth_sim.py` builds the tooth plus a rim in Gmsh (2D plane strain, six-node triangles, refined at both roots), fixes the rim, applies the tip load as a nodal force along the line of action, solves with CalculiX and reads the maximum principal stress at the roots.

## Hand calculation (Lewis)
sigma = Wt / (F m Y) = 854.3 / (10 x 3 x 0.322) = 88.4 MPa, with Y = 0.322 (textbook table value for 20 teeth, 20 degrees).

## Results
| Root element size | Nodes | Max tension, loaded root | FEA / Lewis |
|---|---|---|---|
| 0.4 mm | 1,270 | 172.5 MPa | 1.95 |
| 0.2 mm | 3,398 | 172.7 MPa | 1.95 |
| 0.1 mm | 10,914 | 173.1 MPa | 1.96 |
| 0.05 mm | 39,202 | 173.2 MPa | 1.96 |

Opposite root (0.1 mm mesh): maximum compression -214.0 MPa. Applied load (-49.26, 87.03) N/mm; reaction on the fixed nodes (49.26, -87.03) N/mm.

![One tooth with root fillet](tooth_outline.png)

## Findings
- The root stress converges quickly (0.06 % change between the two finest meshes) and the peak stays at the same position on the fillet.
- Tension is on the loaded root and compression on the opposite one, as expected for a cantilever tooth. Compression is larger because the radial component of the tip load adds uniform compression.
- FEA exceeds Lewis by about 1.96. The Lewis equation has no stress-concentration factor, so FEA above Lewis is the expected direction; the size of the gap has not been checked against published fillet concentration factors.

## Limits
- Root shape is a circular fillet plus a straight line, not the true trochoid of a generated tooth.
- The load is a single force at the tip corner (worst case); real teeth share load and contact at the highest point of single-tooth contact. Stress near the load point is singular and was not read.
- The rim is fully fixed, which makes the tooth slightly stiffer than a real gear.
- Plane strain with a 10 mm face width: no end effects or load distribution across the face.
- Lewis Y comes from a table, not from the geometry.

## Problems found along the way
1. The first thickness check picked the nearest outline node instead of interpolating, so it was off by 0.036 mm; fixed by interpolating at the exact pitch radius.
2. The involute points bunched up near the base circle (shortest segment 0.0034 mm); fixed by spacing them uniformly along the curve.
