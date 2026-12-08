# 01 - Cantilever beam validation

**Goal:** show that the build123d -> Gmsh -> CalculiX pipeline reproduces beam theory before it is used on contact problems.

**Setup:** steel beam 200 x 20 x 10 mm (E = 210000 MPa, nu = 0.3), fixed at x = 0, 100 N downward at x = 200. Units: mm, N, MPa, tonne/mm^3.

## Method
1. `beam_geom.py` builds the beam in build123d and exports STEP.
2. `beam_sim.py` meshes it in Gmsh (physical groups FIXED and TIP, quadratic tets, max size 2.5 mm: 22,317 nodes, 13,002 elements), writes the CalculiX deck, runs `ccx`, and compares tip deflection with theory.
3. `ccx2paraview beam.frd vtu`, then `beam_stress.py` compares bending stress with theory.

Run each script from inside this folder, in the environment listed in the top-level requirements files.

## Hand calculation
I = b h^3 / 12 = 1666.7 mm^4. Tip deflection = F L^3 / (3 E I) = 0.7619 mm. Bending stress = F (L - x) (h/2) / I, which is 60 MPa at the support and 54 MPa at x = 20 mm.

## Results
| Quantity | Theory | FEA | Error |
|---|---|---|---|
| Tip deflection | 0.7619 mm | 0.7579 mm | -0.52 % |
| Stress at x = 20 mm, top | +54.00 MPa | +54.06 MPa | +0.11 % |
| Stress at x = 20 mm, bottom | -54.00 MPa | -54.06 MPa | |
| Stress at x = 0 to 1 mm, top | about 60 MPa | 65.54 MPa | +9 % |

## Discussion
- The deflection is slightly below theory. The model fixes every degree of freedom on the end face, which stops the end from contracting sideways, so it is a little stiffer than the ideal clamp. Shear deformation, which the simple formula ignores, would add only about 0.2 %.
- Stress at the support reads high because of the same constraint: it creates a local stress concentration that beam theory does not contain. Stress is therefore judged away from the support, at x = 20 mm, where it agrees to 0.11 %.
- Mesh convergence is not studied here. It is done in a later project.

## Problems found along the way
- `*CLOAD` applies its value to each node, so the 100 N is divided by the 193 tip nodes.
- Gmsh and CalculiX order the 10 nodes of a quadratic tet differently (the last two are swapped); the deck writer reorders them.
- `ccx2paraview` needs `vtk` installed and crashed on complex eigenvalues; `tools/patch_ccx2paraview.sh` fixes it.
- Gmsh needed extra system libraries (libXft and others) on a fresh Ubuntu.

![Bending stress (XX), deformation scaled x50](beam_stress.png)
