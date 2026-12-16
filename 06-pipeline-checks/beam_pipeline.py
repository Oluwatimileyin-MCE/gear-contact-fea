import math
import os
import re
import subprocess
import sys

import gmsh
import numpy as np

# ---- Units: mm, N, MPa, tonne/mm^3 (never mix) ----
BREAK = os.environ.get("BREAK", "none")      # none, units, nobc, coarse, wrongface, pernode
assert BREAK in ("none", "units", "nobc", "coarse", "wrongface", "pernode", "density"), f"unknown BREAK {BREAK}"

# Reference values, deliberately separate from the inputs under test
LIB = {"E": 210000.0, "NU": 0.3, "RHO": 7.85e-9, "YIELD": 250.0}
SAFETY = 1.5
L, B, H = 200.0, 20.0, 10.0
FORCE = 100.0                                # N, total, downward (-Z)

E, NU, RHO = LIB["E"], LIB["NU"], LIB["RHO"]
MESH_SIZE = 2.5
if BREAK == "density":
    RHO = 7850.0                             # a kg per m3 value entered in tonne per mm3 units
if BREAK == "density":
    RHO = 7850.0                             # a kg per m3 value entered in tonne per mm3 units
if BREAK == "units":
    E = 210.0                                # a GPa value entered in an N/mm^2 deck
if BREAK == "coarse":
    MESH_SIZE = 50.0
JOB = f"pipe_{BREAK}"

# ---- 1. Mesh with Gmsh ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.occ.importShapes("beam_cantilever.step")
gmsh.model.occ.synchronize()


def faces_at_x(x, eps=1e-3):
    box = gmsh.model.getEntitiesInBoundingBox(x - eps, -B, -H, x + eps, B, H, 2)
    return [tag for dim, tag in box]


fixed_faces, tip_faces = faces_at_x(0.0), faces_at_x(L)
assert len(fixed_faces) == 1 and len(tip_faces) == 1, "end faces not found"
volumes = [tag for dim, tag in gmsh.model.getEntities(3)]
pg_fixed = gmsh.model.addPhysicalGroup(2, fixed_faces, name="FIXED")
pg_tip = gmsh.model.addPhysicalGroup(2, tip_faces, name="TIP")
gmsh.model.addPhysicalGroup(3, volumes, name="BEAM")
gmsh.option.setNumber("Mesh.MeshSizeMax", MESH_SIZE)
gmsh.model.mesh.generate(3)
gmsh.model.mesh.setOrder(2)
node_tags, node_xyz, _ = gmsh.model.mesh.getNodes()
node_xyz = np.asarray(node_xyz).reshape(-1, 3)
elem_tags, elem_nodes = gmsh.model.mesh.getElementsByType(11)   # 11 = 10-node tet
elem_nodes = np.asarray(elem_nodes).reshape(-1, 10)
fixed_nodes, _ = gmsh.model.mesh.getNodesForPhysicalGroup(2, pg_fixed)
tip_nodes, _ = gmsh.model.mesh.getNodesForPhysicalGroup(2, pg_tip)
gmsh.finalize()
print(f"mesh: {len(node_tags)} nodes, {len(elem_tags)} tets, {len(fixed_nodes)} fixed nodes, {len(tip_nodes)} tip nodes")


# ---- 2. Write the CalculiX deck ----
def write_set(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    ids = [int(i) for i in ids]
    for k in range(0, len(ids), 8):
        f.write(", ".join(str(i) for i in ids[k:k + 8]) + "\n")


load_set = "FIXED" if BREAK == "wrongface" else "TIP"
load_val = -FORCE if BREAK == "pernode" else -FORCE / len(tip_nodes)   # *CLOAD acts on every node of the set

with open(f"{JOB}.inp", "w") as f:
    f.write("*NODE, NSET=NALL\n")
    for tag, (x, y, z) in zip(node_tags, node_xyz):
        f.write(f"{int(tag)}, {x:.6f}, {y:.6f}, {z:.6f}\n")
    f.write("*ELEMENT, TYPE=C3D10, ELSET=EALL\n")
    for tag, nodes in zip(elem_tags, elem_nodes):
        nodes = nodes[[0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]   # Gmsh -> CalculiX node order
        f.write(f"{int(tag)}, " + ", ".join(str(int(n)) for n in nodes) + "\n")
    write_set(f, "FIXED", fixed_nodes)
    write_set(f, "TIP", tip_nodes)
    f.write("*MATERIAL, NAME=STEEL\n*ELASTIC\n")
    f.write(f"{E}, {NU}\n*DENSITY\n{RHO}\n")
    f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL\n")
    if BREAK != "nobc":
        f.write("*BOUNDARY\nFIXED, 1, 3\n")
    f.write("*STEP\n*STATIC\n*CLOAD\n")
    f.write(f"{load_set}, 3, {load_val:.8f}\n")
    f.write("*NODE FILE\nU\n*EL FILE\nS\n")
    f.write("*NODE PRINT, NSET=TIP\nU\n")
    f.write("*NODE PRINT, NSET=FIXED, TOTALS=ONLY\nRF\n")
    f.write("*END STEP\n")

# ---- 3. Solve ----
run = subprocess.run(["ccx", JOB], capture_output=True, text=True)
log = run.stdout + run.stderr
open(f"{JOB}.log", "w").write(log)


# ---- 4. Readers ----
def section_lines(text, keyword):
    out, grab = [], False
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("*"):
            grab = s.upper().startswith(keyword)
            continue
        if grab and s:
            out.append(s)
    return out


def read_nsets(text):
    sets, name = {}, None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("*"):
            m = re.match(r"\*NSET,\s*NSET=(\w+)", s, re.I)
            name = m.group(1).upper() if m else None
            if name:
                sets[name] = []
        elif name and s:
            sets[name] += [int(v) for v in s.split(",") if v.strip()]
    return sets


def read_tip_uz(path):
    uz, reading = [], False
    for line in open(path):
        if "displacements" in line:
            reading = True
            continue
        if reading:
            cols = line.split()
            if len(cols) == 4:
                uz.append(float(cols[3]))
            elif uz and not cols:
                break
    return np.array(uz)


def total_force(path, setname):
    lines, force = open(path).read().splitlines(), None
    for i, line in enumerate(lines):
        if "total force" in line and setname in line.upper():
            for nxt in lines[i + 1:i + 4]:
                if len(nxt.split()) == 3:
                    force = [float(v) for v in nxt.split()]
                    break
    return force


def read_frd(path, name, ncomp):
    data, inside = {}, False
    for line in open(path):
        if line.startswith(" -4") and line.split()[1] == name:
            inside, data = True, {}
        elif inside and line.startswith(" -3"):
            inside = False
        elif inside and line.startswith(" -1"):
            data[int(line[3:13])] = [float(line[13 + 12 * i:25 + 12 * i]) for i in range(ncomp)]
    return data


deck = open(f"{JOB}.inp").read()
sets = read_nsets(deck)
idx = {int(t): i for i, t in enumerate(node_tags)}
xyz = {int(t): p for t, p in zip(node_tags, node_xyz)}
corners = np.array([[idx[int(n)] for n in row[:4]] for row in elem_nodes])
pts = node_xyz[corners]
mesh_volume = np.abs(np.einsum("ij,ij->i", pts[:, 1] - pts[:, 0],
                               np.cross(pts[:, 2] - pts[:, 0], pts[:, 3] - pts[:, 0]))).sum() / 6.0


# ---- 5. Checks (each reads the files, not the script's own variables) ----
def c_modulus():
    e = float(section_lines(deck, "*ELASTIC")[0].split(",")[0])
    return abs(e / LIB["E"] - 1) < 0.01, f"deck E = {e:g} MPa, library value {LIB['E']:g}"


def c_density():
    r = float(section_lines(deck, "*DENSITY")[0])
    return abs(r / LIB["RHO"] - 1) < 0.01, f"deck density = {r:g}, library value {LIB['RHO']:g}"


def c_mesh_volume():
    return abs(mesh_volume / (L * B * H) - 1) < 0.01, f"mesh volume {mesh_volume:.1f} mm^3, geometry {L * B * H:.1f}"


def c_constraint():
    has = "*BOUNDARY" in deck.upper()
    return has, "boundary condition present" if has else "no *BOUNDARY card in the deck"


def c_load_total():
    name, _dof, val = [s.strip() for s in section_lines(deck, "*CLOAD")[0].split(",")]
    n = len(sets[name.upper()])
    total = float(val) * n
    return abs(total + FORCE) < 0.01 * FORCE, f"{n} nodes x {float(val):.4f} N = {total:.2f} N (design load {-FORCE:.1f} N)"


def c_load_not_on_support():
    name = section_lines(deck, "*CLOAD")[0].split(",")[0].strip().upper()
    common = set(sets[name]) & set(sets["FIXED"])
    return not common, f"load set {name} shares {len(common)} nodes with the fixed set"


def c_solver():
    bad = [l.strip() for l in log.splitlines() if re.search(r"\*(WARNING|ERROR)", l)]
    done = "Job finished" in log and run.returncode == 0
    detail = "job finished" if done else "job did not finish"
    detail += f"; {len(bad)} warning/error lines (first: {bad[0]})" if bad else "; no warnings"
    return done and not bad, detail


def c_equations():
    got = int(re.search(r"number of equations\s+(\d+)", log).group(1))
    want = 3 * (len(node_tags) - len(fixed_nodes))
    return got == want, f"{got} equations, expected 3 x ({len(node_tags)} - {len(fixed_nodes)}) = {want}"


def c_reaction():
    fr = total_force(f"{JOB}.dat", "FIXED")
    assert fr is not None, "no reaction totals in the .dat file"
    ok = abs(fr[2] - FORCE) < 0.01 * FORCE and abs(fr[0]) < 0.01 * FORCE and abs(fr[1]) < 0.01 * FORCE
    return ok, f"reaction ({fr[0]:.2f}, {fr[1]:.2f}, {fr[2]:.2f}) N, expected (0, 0, {FORCE:.1f})"


def c_sign():
    uz = read_tip_uz(f"{JOB}.dat")
    assert uz.size, "no tip displacements in the .dat file"
    return np.mean(uz) < 0, f"mean tip uz = {np.mean(uz):.4g} mm (the load acts downward)"


def c_size():
    uz = read_tip_uz(f"{JOB}.dat")
    assert uz.size, "no tip displacements in the .dat file"
    umax = np.max(np.abs(uz))
    return umax < 0.05 * L, f"largest tip displacement {umax:.4g} mm, limit {0.05 * L:.1f} mm (5 % of the length)"


def c_theory():
    uz = read_tip_uz(f"{JOB}.dat")
    assert uz.size, "no tip displacements in the .dat file"
    theory = FORCE * L**3 / (3 * LIB["E"] * (B * H**3 / 12))
    d = -np.mean(uz)
    err = 100 * (d - theory) / theory
    return abs(err) < 5, f"tip deflection {d:.4g} mm, theory (library E) {theory:.4f} mm, error {err:+.2f} %"


def c_stress():
    S = read_frd(f"{JOB}.frd", "STRESS", 6)
    vm = []
    for n, s in S.items():
        if xyz[n][0] >= 10.0:                       # skip the singular zone at the support
            sxx, syy, szz, sxy, syz, szx = s
            vm.append(math.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                                + 3 * (sxy**2 + syz**2 + szx**2)))
    vmax = np.max(vm)
    limit = LIB["YIELD"] / SAFETY
    return vmax < limit, f"max von Mises (x >= 10 mm) {vmax:.1f} MPa, limit yield/{SAFETY} = {limit:.1f} MPa"


results = []
for name, fn in (("modulus matches the library", c_modulus), ("density matches the library", c_density),
                 ("mesh volume matches the geometry", c_mesh_volume), ("constraint present", c_constraint),
                 ("total load equals the design load", c_load_total), ("load not on the supports", c_load_not_on_support),
                 ("solver finished, no warnings", c_solver), ("equation count", c_equations),
                 ("reaction balances the load", c_reaction), ("deflection direction", c_sign),
                 ("displacement size plausible", c_size), ("deflection against theory", c_theory),
                 ("stress below yield / safety factor", c_stress)):
    try:
        ok, detail = fn()
    except Exception as err:
        ok, detail = False, f"could not evaluate: {err}"
    results.append((name, bool(ok), detail))

width = max(len(n) for n, _, _ in results)
for name, ok, detail in results:
    print(f"{'PASS' if ok else 'FAIL'}  {name:<{width}}  {detail}")
n_fail = sum(1 for _, ok, _ in results if not ok)
print(f"BREAK={BREAK}: {n_fail} of {len(results)} checks failed")
sys.exit(1 if n_fail else 0)
