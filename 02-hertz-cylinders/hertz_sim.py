import os
import subprocess
import sys

import gmsh
import numpy as np

# ---- Units: mm, N, MPa. Plane strain, 1 mm thick, so forces are N per mm ----
FACE_BASE = int(sys.argv[1]) if len(sys.argv) > 1 else 0   # CPE6 edges 1-2, 2-3, 3-1 -> S1, S2, S3 (checked: base 0 gives contact)
MIN_SIZE = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02  # element size at the contact, mm
R, LB, HB = 20.0, 20.0, 20.0     # cylinder radius, block length and height (half model, x >= 0)
E, NU = 210000.0, 0.3
DELTA = 0.005                    # prescribed approach of the cylinder top edge, mm
K_PEN = float(os.environ.get("K_PEN", "1e7"))
JOB = f"hertz_{round(MIN_SIZE * 1000)}um" + ("" if K_PEN == 1e7 else f"_k{round(np.log10(K_PEN))}")

# ---- 1. Geometry and mesh ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
pc = occ.addPoint(0, R, 0)        # cylinder axis
p0c = occ.addPoint(0, 0, 0)       # lowest point of the cylinder (touches the block)
p1c = occ.addPoint(R, R, 0)
l_sym = occ.addLine(pc, p0c)
l_arc = occ.addCircleArc(p0c, pc, p1c)
l_top = occ.addLine(p1c, pc)
cyl = occ.addPlaneSurface([occ.addCurveLoop([l_sym, l_arc, l_top])])
blk = occ.addRectangle(0, -HB, 0, LB, HB)
occ.synchronize()


def curves_in(x0, y0, x1, y1, eps=1e-3):
    found = gmsh.model.getEntitiesInBoundingBox(x0 - eps, y0 - eps, -1, x1 + eps, y1 + eps, 1, 1)
    tags = [t for d, t in found]
    assert len(tags) == 1, f"expected one curve in box {(x0, y0, x1, y1)}, found {tags}"
    return tags[0]


c_blk_top = curves_in(0, 0, LB, 0)
c_blk_sym = curves_in(0, -HB, 0, 0)
c_blk_bot = curves_in(0, -HB, LB, -HB)
c_cyl_top = curves_in(0, R, R, R)
c_cyl_sym = curves_in(0, 0, 0, R)

pg = {}
for name, curve in (("CYLTOP", c_cyl_top), ("CYLSYM", c_cyl_sym), ("BLKSYM", c_blk_sym),
                    ("BLKBOT", c_blk_bot), ("BLKTOP", c_blk_top)):
    pg[name] = gmsh.model.addPhysicalGroup(1, [curve], name=name)

gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
pts = [t for d, t in gmsh.model.getEntitiesInBoundingBox(-1e-3, -1e-3, -1, 1e-3, 1e-3, 1, 0)]
assert len(pts) == 2, "expected the two contact vertices"
fld = gmsh.model.mesh.field
fld.add("Distance", 1)
fld.setNumbers(1, "PointsList", pts)
fld.add("Threshold", 2)
fld.setNumber(2, "InField", 1)
fld.setNumber(2, "SizeMin", MIN_SIZE)
fld.setNumber(2, "SizeMax", 2.5)
fld.setNumber(2, "DistMin", 0.6)
fld.setNumber(2, "DistMax", 10.0)
fld.setAsBackgroundMesh(2)
gmsh.option.setNumber("Mesh.Algorithm", 6)
gmsh.model.mesh.generate(2)
gmsh.model.mesh.setOrder(2)

nt, nxyz, _ = gmsh.model.mesh.getNodes()
xyz = {int(t): p for t, p in zip(nt, np.asarray(nxyz).reshape(-1, 3))}


def triangles(surf):
    types, tags, nodes = gmsh.model.mesh.getElements(2, surf)
    assert list(types) == [9], "expected 6-node triangles"
    el = np.asarray(tags[0], dtype=int)
    nd = np.asarray(nodes[0], dtype=int).reshape(-1, 6).copy()
    for i, n in enumerate(nd):                       # make every triangle counter-clockwise
        a, b, c = (xyz[int(t)] for t in n[:3])
        if (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]) < 0:
            nd[i] = n[[0, 2, 1, 5, 4, 3]]
    return el, nd


cyl_el, cyl_nd = triangles(cyl)
blk_el, blk_nd = triangles(blk)
assert not (set(cyl_nd.ravel()) & set(blk_nd.ravel())), "the two bodies share nodes"


def edge_map(el, nd):
    emap = {}
    for e, n in zip(el, nd):
        for k, (a, b) in enumerate(((n[0], n[1]), (n[1], n[2]), (n[2], n[0])), start=1):
            emap[frozenset((int(a), int(b)))] = (int(e), k)
    return emap


def surface_entries(curve, emap):
    types, tags, nodes = gmsh.model.mesh.getElements(1, curve)
    assert list(types) == [8], "expected 3-node line elements"
    out = []
    for a, b, _mid in np.asarray(nodes[0], dtype=int).reshape(-1, 3):
        e, k = emap[frozenset((int(a), int(b)))]
        out.append((e, FACE_BASE + k))
    return out


slave = surface_entries(l_arc, edge_map(cyl_el, cyl_nd))
master = surface_entries(c_blk_top, edge_map(blk_el, blk_nd))


def group_nodes(name):
    tags, _ = gmsh.model.mesh.getNodesForPhysicalGroup(1, pg[name])
    return sorted(int(t) for t in tags)


sets = {name: group_nodes(name) for name in pg}
gmsh.finalize()
print(f"mesh: {len(xyz)} nodes, {len(cyl_el)} + {len(blk_el)} triangles, "
      f"{len(slave)} slave faces, {len(master)} master faces")


# ---- 2. CalculiX input deck ----
def write_set(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    for k in range(0, len(ids), 8):
        f.write(", ".join(str(i) for i in ids[k:k + 8]) + "\n")


with open(f"{JOB}.inp", "w") as f:
    f.write("*NODE, NSET=NALL\n")
    for t, (x, y, z) in sorted(xyz.items()):
        f.write(f"{t}, {x:.8f}, {y:.8f}, 0.0\n")
    for name, el, nd in (("ECYL", cyl_el, cyl_nd), ("EBLK", blk_el, blk_nd)):
        f.write(f"*ELEMENT, TYPE=CPE6, ELSET={name}\n")
        for e, n in zip(el, nd):
            f.write(f"{e}, " + ", ".join(str(int(t)) for t in n) + "\n")
    for name, ids in sets.items():
        write_set(f, name, ids)
    f.write(f"*MATERIAL, NAME=STEEL\n*ELASTIC\n{E}, {NU}\n")
    f.write("*SOLID SECTION, ELSET=ECYL, MATERIAL=STEEL\n")
    f.write("*SOLID SECTION, ELSET=EBLK, MATERIAL=STEEL\n")
    f.write("*SURFACE, NAME=SLAVE_S, TYPE=ELEMENT\n")
    for e, face in slave:
        f.write(f"{e}, S{face}\n")
    f.write("*SURFACE, NAME=MASTER_S, TYPE=ELEMENT\n")
    for e, face in master:
        f.write(f"{e}, S{face}\n")
    f.write("*SURFACE INTERACTION, NAME=SI\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n")
    f.write(f"{K_PEN}\n")
    f.write("*CONTACT PAIR, INTERACTION=SI, TYPE=NODE TO SURFACE\nSLAVE_S, MASTER_S\n")
    f.write("*STEP, INC=500\n*STATIC\n0.05, 1., 1.e-6, 0.1\n")
    f.write("*BOUNDARY\nCYLSYM, 1, 1\nBLKSYM, 1, 1\nBLKBOT, 2, 2\n")
    f.write(f"CYLTOP, 2, 2, {-DELTA}\n")
    f.write("*NODE FILE\nU\n*EL FILE\nS\n")
    f.write("*NODE PRINT, NSET=CYLTOP, TOTALS=ONLY\nRF\n")
    f.write("*END STEP\n")

# ---- 3. Solve ----
run = subprocess.run(["ccx", JOB], capture_output=True, text=True)
open(f"{JOB}.log", "w").write(run.stdout + run.stderr)
if run.returncode != 0 or "Job finished" not in run.stdout:
    print("".join(run.stdout.splitlines(True)[-25:]))
    sys.exit(f"ccx failed, see {JOB}.log")
print("ccx: job finished")


# ---- 4. Read results ----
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


S = read_frd(f"{JOB}.frd", "STRESS", 6)       # SXX, SYY, SZZ, SXY, SYZ, SZX
force = total_force(f"{JOB}.dat", "CYLTOP")
assert S, "no STRESS block parsed from the .frd file"
assert force, "no total force parsed from the .dat file"
fy = abs(force[1])                       # reaction on the half model, N per mm

top = sorted((xyz[n][0], -S[n][1]) for n in sets["BLKTOP"] if n in S)   # (x, contact pressure)
xs, ps = np.array([t[0] for t in top]), np.array([t[1] for t in top])
p_peak = (0.5 * (ps[:-1] + ps[1:])).max()   # pair-averaged: raw nodal values alternate high/low
if p_peak <= 0 or fy < 1e-6:
    sys.exit("No contact detected. Rerun with the other face numbering: python hertz_sim.py 0")
integral = (np.trapezoid if hasattr(np, "trapezoid") else np.trapz)(ps, xs)
b_fe = xs[ps > 0.1 * p_peak].max()
axis = [(abs(S[n][0] - S[n][1]) / 2, -xyz[n][1]) for n in sets["BLKSYM"] if n in S]
tau_fe, depth_fe = max(axis)

W = 2 * fy                               # full line load, N per mm
e_star = E / (2 * (1 - NU**2))
b_th = np.sqrt(4 * W * R / (np.pi * e_star))
p0_th = 2 * W / (np.pi * b_th)
err_p = 100 * (p_peak - p0_th) / p0_th
err_eq = 100 * (integral - fy) / fy

print(f"line load W (from the reaction force) = {W:.1f} N/mm")
print(f"Hertz for that load:  b = {b_th:.4f} mm | p0 = {p0_th:.1f} MPa | "
      f"tau_max = {0.30 * p0_th:.1f} MPa at {0.786 * b_th:.4f} mm")
print(f"FEA:                  b = {b_fe:.4f} mm (+/- element size) | p0 = {p_peak:.1f} MPa | "
      f"tau_max = {tau_fe:.1f} MPa at {depth_fe:.4f} mm")
print(f"peak pressure error {err_p:+.2f} % | pressure integral vs reaction force {err_eq:+.2f} %")
print("PASS" if abs(err_p) < 5 and abs(err_eq) < 3 else "CHECK: paste this output")
