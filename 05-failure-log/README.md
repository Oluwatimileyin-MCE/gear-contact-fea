# 05 - Failure log

Everything that went wrong or misled while building this repo, with the symptom, the message, the cause and the fix. Entries marked "untested" are explanations I believe but did not verify.

## Environment and tooling
| # | Symptom | Message | Cause | Fix |
|---|---|---|---|---|
| 1 | Linux commands rejected; `wsl` printed install help | `Windows Subsystem for Linux has no installed distributions`; `sudo : The term 'sudo' is not recognized` | No Linux distribution installed, WSL kernel missing; Linux commands were typed at the PowerShell prompt | `wsl --update`, `wsl --install -d Ubuntu`; run Linux commands only at the `user@host:~$` prompt |
| 2 | `import gmsh` fails on a fresh Ubuntu | `OSError: libXft.so.2: cannot open shared object file` | Gmsh's shared library needs X11 system libraries that a minimal install lacks | `sudo apt install libxft2 libxrender1 libxinerama1 libxcursor1` and a few more X11 libraries |
| 3 | OCP viewer errors although the geometry was fine | `Unexpected error talking to the viewer ... ValueError: Port could not be cast to integer value as 'None'` | `show()` ran before the viewer panel was open | Open the viewer first (port 3939) and run again |
| 4 | `ccx2paraview` crashed twice | `ImportError: Module vtk is not available`, then `TypeError: '<' not supported between instances of 'complex' and 'complex'` | vtk not installed; the tool sorts eigenvalues from a general solver that can return complex values for a symmetric stress tensor | `pip install vtk`; replace `np.linalg.eigvals` by `eigvalsh` (patch script in `tools/`) |
| 5 | VS Code server install failed | `gzip: stdin: unexpected end of file`, `tar: Unexpected EOF in archive` | Download interrupted | Run `code .` again |
| 6 | A pasted block ran from the wrong folder and committed a stray results file to the repo root | `git: 'pushcd' is not a git command`; `[200~cd: command not found` | The terminal glued two pasted blocks together and added a paste marker | `git rm` the file; paste one block at a time and wait for the prompt |

## Simulation: wrong or misleading results
| # | Symptom | How it showed | Cause | Fix |
|---|---|---|---|---|
| 7 | Beam deflection came out below theory, though I had predicted above | FEA 0.7579 mm vs 0.7619 mm (-0.52 %) | Wrong expectation: shear adds only about 0.2 %, while the fully fixed end face restrains sideways contraction and stiffens the beam (likely, untested) | Report the difference and the explanation; judge stress away from the support (+0.11 % at x = 20 mm; +9 % at the support itself is the singularity) |
| 8 | Contact analysis finished with no contact | Reaction force and peak pressure about zero; the script stopped with "No contact detected" | Wrong 2D face numbering for the contact surfaces (S3 to S5 instead of S1 to S3) | Face base 0; check that the reaction force is nonzero before trusting any output |
| 9 | Result parser failed | `AssertionError: could not read stresses or reaction force` | The `.frd` block is called `STRESS`, my parser looked for `S` | Match the block name |
| 10 | Peak contact pressure 11 % high and getting worse with a finer mesh | Pressure plot: nodal values alternate high/low along the contact | Nodal pressure from quadratic elements oscillates; the maximum picks the peaks (likely cause: load sharing between corner and mid-side nodes, untested) | Use the pair-averaged pressure; converged to Hertz within 0.1 % |
| 11 | Gear tooth geometry problems | Tooth thickness 0.036 mm off; shortest outline segment 0.0034 mm; sharp root corner | Thickness check used the nearest node instead of interpolating; involute points bunched near the base circle; no root fillet | Interpolate at the exact pitch radius; sqrt spacing of points; fillet of radius 0.38 m |
| 12 | Gear pair contact: peak 5 % low and the contact width growing away from theory as the mesh was refined | b 0.0636, 0.0643, 0.0644, 0.0653 mm against Hertz 0.0602 mm | Penalty stiffness K = 1e7 too soft for a patch only 0.12 mm wide (overlap about 19 % of the gap scale) | K = 1e8 (peak within 0.6 %, width converging); K = 1e9 over-stiff, peak drifts upward (+1.5 % to +2.75 %) |
| 13 | First explanation for entry 12 was wrong | Spline curvature at the pitch point within 0.5 to 0.8 % of exact | Hypothesis (flat spline end) tested and rejected | Test one hypothesis at a time |
| 14 | Peak pressure 8 to 10 % high at the ends of the contact path | Mesh refinement did not help (+8.15 %, +10.38 %, +8.90 %) | Coarse flank splines: curvature 11.4 % off at rho = 4 mm, 4.9 % at 6 mm (mechanism by which this raised the pressure not identified) | 120 and 100 spline points; all five positions then within -0.75 % to +1.58 % |
| 15 | A good-looking result that was an accident | K = 1e7 gave -0.5 % at rho1 = 4 mm with coarse splines, while the contact width was 9 % too wide | Two errors cancelling | Check width and profile as well as the peak |
| 16 | Mirror positions disagree by about 2 points | +1.38 % at rho1 = 6.0 vs -0.62 % at 14.521; +1.58 % vs -0.75 % | Slave/master roles swap between mirror positions in node-to-surface contact (possible, untested) | Reported as a limit |

## Checks that caught problems
- Reactions equal and opposite, contact force at the line-of-action angle, pressure integral equal to the force: these separated model-setup errors from accuracy questions.
- Comparing against theory at several mesh sizes: a result that moves away from theory when the mesh is refined points to a setting (penalty, geometry), not to the mesh.
- Plotting the pressure profile, not only its maximum.
- Checking the geometry independently of the solver (thickness, curvature).
- Varying one setting at a time, and treating agreement at one setting as possibly accidental.

## Deliberate failures (cantilever beam, `run_beam_breaks.sh`, raw output in `beam_breaks_output.txt`)
One error introduced at a time into the validated beam pipeline (correct answer: 0.7619 mm at the tip). In all five cases CalculiX printed "Job finished" and no warning; the solver is not the safety net.

| Break | What the script printed | Solver message | Cause | How it can be caught |
|---|---|---|---|---|
| Wrong units: E = 210 instead of 210000 | Tip deflection 757.9 mm on a 200 mm beam, yet **PASS** (reference 761.9 mm, -0.52 %) | None | Wrong input; the hand-calculation reference used the same E, so the comparison could not see it | Plausibility checks on the input (E in the range of steel) and on the result (deflection far below the beam length); never derive the reference from the inputs under test |
| Missing constraint (no boundary condition) | Tip deflection 5.48e9 mm | None: factorisation completed, one iteration; the log shows 66951 equations = 3 x 22317 nodes, so no degrees of freedom were removed (intact model: 66372) | Rigid-body motion: singular stiffness matrix factored without complaint | Displacement bound; equation count below 3 x nodes; reaction forces balancing the applied load |
| Very coarse mesh (50 mm instead of 2.5 mm) | 448 nodes, 191 tets; deflection 0.7529 mm (-1.18 %), **PASS** | None | Coarse mesh; quadratic tetrahedra are accurate in bending, so deflection barely suffers (stress was not checked on this mesh) | Mesh-convergence study; check stress as well as deflection |
| Load on the wrong face (applied to the fixed nodes) | Tip deflection 0.0000 mm (-100 %) | None | The force goes straight into the supports | Deflection of zero under a nonzero load; reaction balance; check the load set |
| Full 100 N on each of 193 tip nodes | Tip deflection 146.28 mm, 193 times the correct 0.7579 mm | None | `*CLOAD` applies its value to every node of the set | Error ratio equals the node count (193); sum of nodal loads in the deck equals the total load |

Two of my own predictions were wrong: I expected a solver error for the missing constraint, and I expected the wrong-units case to fail. A keyword search for "zero" in the logs also gave false matches (the line "number of nonzero lower triangular matrix elements"), so keyword searches of solver logs need care.

## Follow-up
The checks that would have caught each of these five breaks (plus a density unit slip) were built in `06-pipeline-checks`, with a table of which check caught which error. The coarse mesh passes all single-run checks and needs a convergence study instead.
