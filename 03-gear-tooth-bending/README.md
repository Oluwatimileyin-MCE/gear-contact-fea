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
- FEA exceeds Lewis by about 1.96. The Lewis equation has no stress-concentration factor, so FEA above Lewis is the expected direction; the gap is quantified in the next section.

## Limits
- Root shape is a circular fillet plus a straight line, not the true trochoid of a generated tooth.
- The load is a single force at the tip corner (worst case); real teeth share load and contact at the highest point of single-tooth contact. Stress near the load point is singular and was not read.
- The rim is fully fixed, which makes the tooth slightly stiffer than a real gear.
- Plane strain with a 10 mm face width: no end effects or load distribution across the face.
- Lewis Y comes from a table, not from the geometry.

## Problems found along the way
1. The first thickness check picked the nearest outline node instead of interpolating, so it was off by 0.036 mm; fixed by interpolating at the exact pitch radius.
2. The involute points bunched up near the base circle (shortest segment 0.0034 mm); fixed by spacing them uniformly along the curve.

## Stress concentration factor (nominal-stress check)
`tooth_nominal.py` takes three sections through the tooth and computes the nominal stress from statics (axial part from the force component along the tooth axis, bending part from its moment about the section centre), then divides the FEA peak stresses (173.1 MPa tension, 214.0 MPa compression) by it.

| Reference section | Nominal tension | Nominal compression | Kt (tension) | Kt (compression) |
|---|---|---|---|---|
| 30 degree tangent point | 95.1 MPa | -113.3 MPa | 1.82 | 1.89 |
| Fillet/wall junction | 93.4 MPa | -112.7 MPa | 1.85 | 1.90 |
| Wall, 0.4 mm further | 82.8 MPa | -101.8 MPa | 2.09 | 2.10 |

- Kt is about 1.8 to 1.9 at the two sections on the fillet, and tension and compression agree within 4 % at each section.
- Kt depends on the reference section: further up the wall the nominal stress drops (shorter lever arm) while the FEA peak stays at the fillet, so the ratio rises to 2.1. Kt must be quoted with its reference section.
- The nominal tension at the 30 degree section (95.1 MPa) is within about 8 % of the Lewis value (88.4 MPa), so FEA/Lewis = 1.96 is mostly the fillet concentration. This also makes the tabulated Y plausible, but only roughly: Lewis uses its own critical section and ignores the radial force component.
- Not yet compared with a published concentration-factor chart.
- Beam theory is applied to a stubby tooth (about as long as it is thick), so the nominal stress is approximate.

## Note on the Lewis form factor
Y = 0.322 for 20 teeth, 20 degree full-depth, is the value in Shigley's Table 14-2 (checked against a reproduction of the table in course notes), used with sigma = Wt / (F m Y). Other sources tabulate different values under different conventions (a curve fit of the same data gives about 0.319; one other textbook table gives 0.283), so Y must come from the same source as the equation form. The derivation of Y neglects the radial force component, which the FEA includes.
