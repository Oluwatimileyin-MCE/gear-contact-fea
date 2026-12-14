# 02 - Hertz line contact

**Goal:** show that the contact pipeline (Gmsh, CalculiX contact, post-processing) reproduces Hertz theory before it is used on gears.

**Setup:** steel cylinder, R = 20 mm, pressed onto a steel block (E = 210000 MPa, nu = 0.3). 2D plane strain, half model with symmetry, CPE6 elements, frictionless node-to-surface penalty contact (1e7 MPa/mm). The cylinder is displaced 0.005 mm; the reaction force sets the load. Hertz is then evaluated for the measured line load (W = 162.3 N/mm).

## Hand calculation
b = sqrt(4 W R* / (pi E*)) = 0.1892 mm, p0 = 2W / (pi b) = 546.0 MPa, tau_max = 0.30 p0 = 163.8 MPa at 0.786 b = 0.149 mm below the surface. R* = 20 mm, E* = E / (2 (1 - nu^2)) = 115385 MPa.

## Mesh convergence (element size at the contact)
| Size | Nodes | Raw max nodal p | Pair-averaged p0 | Error vs Hertz | b (mm) | tau_max (MPa) |
|---|---|---|---|---|---|---|
| 0.08 mm | 2,113 | 556.1 | 533.3 | -2.27 % | 0.1990 | 167.4 |
| 0.04 mm | 4,061 | 562.0 | 533.6 | -2.25 % | 0.1790 | 162.9 |
| 0.02 mm | 10,250 | 589.5 | 541.7 | -0.77 % | 0.1875 | 161.9 |
| 0.01 mm | 32,033 | 608.8 | 543.8 | -0.39 % | 0.1897 | 162.0 |
| 0.005 mm | 115,037 | 605.7 | 545.6 | -0.08 % | 0.1942 | 161.9 |

Hertz: p0 = 546.0 MPa, b = 0.1892 mm, tau_max = 163.8 MPa. The last mesh refinement changes the pair-averaged p0 by 0.3 percentage points.

![Pair-averaged pressure vs Hertz](hertz_pressure_smoothed.png)
![Raw nodal pressure vs Hertz](hertz_pressure_profile.png)

## Findings
- The raw nodal maximum overstates the peak pressure by up to 11 %, and the error grows as the mesh is refined. The nodal values alternate high and low along the contact (see the raw plot); averaging neighbouring nodes removes this and the result converges to Hertz. A single nodal maximum is not a reliable contact-pressure metric.
- Contact half-width agrees with Hertz to within about one element size, and the subsurface maximum shear stress converges to 161.9 MPa (1.2 % below Hertz) at about 0.15 mm depth, as predicted.
- Likely cause of the alternation: load sharing between corner and mid-side nodes of quadratic elements in node-to-surface contact. Not tested.

## Limits
One geometry and one load level; frictionless; penalty stiffness checked in the section below; the cause of the alternation not isolated; the pair-averaged integral drops the first half-interval at x = 0.

## Failures along the way
1. **Silent no-contact:** with the wrong 2D face numbering (S3 to S5 instead of S1 to S3) CalculiX converged and finished with zero contact. Found by checking that the reaction force and the peak pressure were positive.
2. The first result parser looked for a block called `S`; CalculiX writes it as `STRESS`.
3. Reading the raw nodal maximum gave an error that grew with mesh refinement; the profile plot exposed the alternation.

## Note on the contact half-width column
b is the outermost surface node whose pressure exceeds 10 % of the peak. The convergence table's b values were measured against the raw nodal maximum; the current `hertz_sim.py` measures against the pair-averaged maximum, which moves b outward by about half an element (for example 0.1946 mm instead of 0.1897 mm at 0.01 mm). Both are within one element of the Hertz value (0.1893 mm). A threshold crossing cannot resolve b better than the element size, so b is a coarse check; the pressure profile and tau_max are the stronger checks.

## Penalty-stiffness check (K = 1e7, 1e8, 1e9 MPa/mm)
Project 4 showed that a soft penalty can bias a narrow contact, so the penalty was varied here too (`penalty_sweep.txt`). Peak-pressure error against Hertz for the measured load (pair-averaged):

| Element size | K = 1e7 | K = 1e8 | K = 1e9 |
|---|---|---|---|
| 0.02 mm | -0.77 % | -0.35 % | +0.30 % |
| 0.01 mm | -0.39 % | +0.19 % | -0.01 % |
| 0.005 mm | -0.08 % | +0.56 % | +0.08 % |

- All nine results are within 0.8 % of Hertz, so this contact is insensitive to the penalty in this range. The measured line load changes only from 162.3 to 163.6 N/mm.
- The maximum subsurface shear stress agrees with Hertz within about 1.2 % for all three values (161.9 MPa at K = 1e7, 1.2 % low; 165.7 to 166.2 MPa at K = 1e8 and 1e9, 0.8 to 1.1 % high).
- Why it holds here and not in project 4: the contact is about three times wider (half-width 0.19 mm against 0.06 mm), so the penalty overlap is a much smaller fraction of the geometric gap (about 6 % against about 19 %).
