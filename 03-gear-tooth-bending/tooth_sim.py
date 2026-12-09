import math
import subprocess
import sys

import gmsh
import numpy as np

from gear_tooth_geometry import (M, Z, R_BASE, R_TIP, R_ROOT, involute_flank, root_fillet)

# ---- Units: mm, N, MPa. Plane strain; loads are per mm of face width ----
ROOT_SIZE = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1    # element size at the roots, mm
FAR_SIZE = 1.0
E, NU = 210000.0, 0.3
FN, FACE = 1000.0, 10.0           # normal tip load (N) and face width (mm)
LOAD = FN / FACE                  # N per mm of face width
R_IN = R_ROOT - 3.0 * M           # inner radius of the rim
JOB = f"tooth_{round(ROOT_SIZE * 1000)}um"

# ---- 1. Geometry: lower half of the tooth outline, mirrored for the upper half ----
flank, theta0 = involute_flank(30)
fillet, th_c = root_fillet(theta0)
root_a = R_ROOT * np.array([[math.cos(a), math.sin(a)] for a in np.linspace(-math.pi / Z, th_c, 8)])
wall = np.linspace(fillet[-1], flank[0], 4)[1:-1]
lower = np.vstack((root_a, fillet[1:], wall, flank))
upper = lower * np.array([1, -1])

# load direction: along the line of action, into the material at the lower tip corner
t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
d0 = np.array([-math.sin(t_tip), math.cos(t_tip)])
c, s = math.cos(theta0), math.sin(theta0)
fdir = np.array([c * d0[0] - s * d0[1], s * d0[0] + c * d0[1]])
FX, FY = LOAD * fdir
psi = math.atan2(flank[-1, 1], flank[-1, 0])
e_theta = np.array([-math.sin(psi), math.cos(psi)])
print(f"load direction makes {math.degrees(math.acos(fdir @ e_theta)):.2f} deg with the tooth tangent "
      f"(should be {math.degrees(math.acos(R_BASE / R_TIP)):.2f})")

# ---- 2. Gmsh model and mesh ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
pl = [occ.addPoint(x, y, 0) for x, y in lower]
pu = [occ.addPoint(x, y, 0) for x, y in upper]
c0 = occ.addPoint(0, 0, 0)
qa = occ.addPoint(R_IN * math.cos(-math.pi / Z), R_IN * math.sin(-math.pi / Z), 0)
qb = occ.addPoint(R_IN * math.cos(math.pi / Z), R_IN * math.sin(math.pi / Z), 0)
low, up = occ.addSpline(pl), occ.addSpline(pu)
tip = occ.addCircleArc(pl[-1], c0, pu[-1])
side_a, side_b = occ.addLine(pl[0], qa), occ.addLine(pu[0], qb)
arc_in = occ.addCircleArc(qa, c0, qb)
surf = occ.addPlaneSurface([occ.addCurveLoop([low, tip, -up, side_b, -arc_in, -side_a])])
occ.synchronize()

pg = {"LOW": gmsh.model.addPhysicalGroup(1, [low], name="LOW"),
      "UP": gmsh.model.addPhysicalGroup(1, [up], name="UP"),
      "FIXED": gmsh.model.addPhysicalGroup(1, [arc_in, side_a, side_b], name="FIXED")}

for opt in ("Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature", "Mesh.MeshSizeExtendFromBoundary"):
    gmsh.option.setNumber(opt, 0)
fld = gmsh.model.mesh.field
fld.add("Box", 1)
for key, val in (("VIn", ROOT_SIZE), ("VOut", FAR_SIZE), ("XMin", 25.5), ("XMax", 28.8),
                 ("YMin", -4.8), ("YMax", 4.8), ("ZMin", -1), ("ZMax", 1), ("Thickness", 2.0)):
    fld.setNumber(1, key, val)
fld.setAsBackgroundMesh(1)
gmsh.model.mesh.generate(2)
gmsh.model.mesh.setOrder(2)

nt, nxyz, _ = gmsh.model.mesh.getNodes()
xyz = {int(t): p for t, p in zip(nt, np.asarray(nxyz).reshape(-1, 3))}
types, etags, enodes = gmsh.model.mesh.getElements(2, surf)
assert list(types) == [9], "expected 6-node triangles"
el = np.asarray(etags[0], dtype=int)
nd = np.asarray(enodes[0], dtype=int).reshape(-1, 6).copy()
for i, n in enumerate(nd):                       # counter-clockwise corner order
    a, b, cc = (xyz[int(t)] for t in n[:3])
    if (b[0] - a[0]) * (cc[1] - a[1]) - (cc[0] - a[0]) * (b[1] - a[1]) < 0:
        nd[i] = n[[0, 2, 1, 5, 4, 3]]
sets = {name: sorted(int(t) for t in gmsh.model.mesh.getNodesForPhysicalGroup(1, g)[0])
        for name, g in pg.items()}
load_node = int(gmsh.model.mesh.getNodes(0, pl[-1])[0][0])
gmsh.finalize()
used = sorted(set(int(t) for t in nd.ravel()))
print(f"mesh: {len(used)} nodes, {len(el)} triangles, element size at the roots {ROOT_SIZE} mm")


# ---- 3. CalculiX deck ----
def write_set(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    for k in range(0, len(ids), 8):
        f.write(", ".join(str(i) for i in ids[k:k + 8]) + "\n")


with open(f"{JOB}.inp", "w") as f:
    f.write("*NODE, NSET=NALL\n")
    for t in used:
        f.write(f"{t}, {xyz[t][0]:.8f}, {xyz[t][1]:.8f}, 0.0\n")
    f.write("*ELEMENT, TYPE=CPE6, ELSET=EALL\n")
    for e, n in zip(el, nd):
        f.write(f"{e}, " + ", ".join(str(int(t)) for t in n) + "\n")
    write_set(f, "FIXED", sets["FIXED"])
    f.write(f"*NSET, NSET=LOADNODE\n{load_node}\n")
    f.write(f"*MATERIAL, NAME=STEEL\n*ELASTIC\n{E}, {NU}\n*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL\n")
    f.write("*BOUNDARY\nFIXED, 1, 2\n")
    f.write("*STEP\n*STATIC\n*CLOAD\n")
    f.write(f"LOADNODE, 1, {FX:.8f}\nLOADNODE, 2, {FY:.8f}\n")
    f.write("*NODE FILE\nU\n*EL FILE\nS\n*NODE PRINT, NSET=FIXED, TOTALS=ONLY\nRF\n*END STEP\n")

run = subprocess.run(["ccx", JOB], capture_output=True, text=True)
open(f"{JOB}.log", "w").write(run.stdout + run.stderr)
if run.returncode != 0 or "Job finished" not in run.stdout:
    print("".join(run.stdout.splitlines(True)[-25:]))
    sys.exit(f"ccx failed, see {JOB}.log")
print("ccx: job finished")


# ---- 4. Results ----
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


def total_force(path, setname):
    lines, force = open(path).read().splitlines(), None
    for i, line in enumerate(lines):
        if "total force" in line and setname in line.upper():
            for nxt in lines[i + 1:i + 4]:
                if len(nxt.split()) == 3:
                    force = [float(v) for v in nxt.split()]
                    break
    return force


def principal(sv):
    mid, rad = 0.5 * (sv[0] + sv[1]), math.hypot(0.5 * (sv[0] - sv[1]), sv[3])
    return mid + rad, mid - rad


S = read_frd(f"{JOB}.frd", "STRESS", 6)
rf = total_force(f"{JOB}.dat", "FIXED")
assert S and rf, "could not read the stresses or the reaction force"
print(f"applied load ({FX:.2f}, {FY:.2f}) N/mm | reaction on the fixed nodes ({rf[0]:.2f}, {rf[1]:.2f}) N/mm")

radius = lambda n: math.hypot(xyz[n][0], xyz[n][1])
loaded = [n for n in sets["LOW"] if radius(n) < R_BASE + 0.3 and n in S]
opposite = [n for n in sets["UP"] if radius(n) < R_BASE + 0.3 and n in S]
s1, n1 = max((principal(S[n])[0], n) for n in loaded)
s2, n2 = min((principal(S[n])[1], n) for n in opposite)
alpha_tip = math.acos(R_BASE / R_TIP)
lewis = FN * math.cos(alpha_tip) / (FACE * M * 0.322)
print(f"loaded-side root, max tension:  {s1:7.1f} MPa at r = {radius(n1):.2f} mm, angle {math.degrees(math.atan2(xyz[n1][1], xyz[n1][0])):.2f} deg")
print(f"opposite root, max compression: {s2:7.1f} MPa at r = {radius(n2):.2f} mm")
print(f"Lewis: {lewis:.1f} MPa | FEA / Lewis = {s1 / lewis:.2f}")
