import math
import os
import subprocess
import sys

import gmsh
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "03-gear-tooth-bending"))
from gear_tooth_geometry import ALPHA, M, R_BASE, R_PITCH, R_ROOT, R_TIP, Z, inv, root_fillet

# ---- Units: mm, N, MPa. Plane strain, loads per mm of face width ----
RHO_P = R_PITCH * math.sin(ALPHA)            # radius of curvature of each flank at the pitch point
PATH = 2 * RHO_P                             # rho1 + rho2 anywhere on the contact path
RHO_TIP = math.sqrt(R_TIP**2 - R_BASE**2)    # radius of curvature at the tooth tip
args = [a for a in sys.argv[1:] if a != "layout"]
LAYOUT = "layout" in sys.argv[1:]
RHO1 = float(args[0]) if len(args) > 0 else RHO_P            # gear 1's radius of curvature at the contact
CONTACT_SIZE = float(args[1]) if len(args) > 1 else 0.005    # element size at the contact, mm
DELTA = float(args[2]) if len(args) > 2 else 0.004           # rim rotation, as mm at the pitch radius
RHO2 = PATH - RHO1
assert PATH - RHO_TIP + 0.3 < RHO1 < RHO_TIP - 0.3, (
    f"rho1 must lie between {PATH - RHO_TIP + 0.3:.2f} and {RHO_TIP - 0.3:.2f} mm")
FACE_BASE = 0                                # CPE6 edge k -> S(k + FACE_BASE), verified in project 2
FAR_SIZE = 0.4
E, NU = 210000.0, 0.3
K_PEN = float(os.environ.get("K_PEN", "1e8"))
R_IN = R_ROOT - 3.0 * M
JOB = f"pos_r{round(RHO1 * 100)}_{round(CONTACT_SIZE * 1000)}um_k{round(math.log10(K_PEN))}"

# ---- Tooth frame (axis on +x) ----
theta0 = -math.pi / (2 * Z) - inv(ALPHA)


def involute(t):
    t = np.asarray(t, dtype=float)
    x = R_BASE * (np.cos(t) + t * np.sin(t))
    y = R_BASE * (np.sin(t) - t * np.cos(t))
    c, s = math.cos(theta0), math.sin(theta0)
    return np.column_stack((c * x - s * y, s * x + c * y))


t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
fillet, th_c = root_fillet(theta0, 10)
root_a = R_ROOT * np.array([[math.cos(a), math.sin(a)] for a in np.linspace(-math.pi / Z, th_c, 8)])
wall = np.linspace(fillet[-1], involute([0.0])[0], 4)[1:-1]
low_A = np.vstack((root_a, fillet[1:], wall))
mirror = lambda p: p * np.array([1.0, -1.0])


def rotate(p, a):                            # counter-clockwise by a
    c, s = math.cos(a), math.sin(a)
    return p @ np.array([[c, s], [-s, c]])


def reflect(q):                              # point reflection through the pitch point
    return np.column_stack((2 * R_PITCH - q[:, 0], -q[:, 1]))


# ---- Contact point on the line of action ----
t1, t2 = RHO1 / R_BASE, RHO2 / R_BASE
phi1, phi2 = ALPHA - t1 - theta0, ALPHA - t2 - theta0
T1 = lambda p: rotate(p, phi1)
T2 = lambda p: reflect(rotate(p, phi2))
u = np.array([math.sin(ALPHA), -math.cos(ALPHA)])              # unit vector along the line of action
Q = np.array([R_PITCH, 0.0]) + (RHO1 - RHO_P) * u


def flanks(t_split):
    return (involute(t_split * np.sqrt(np.linspace(0, 1, 120))), involute(np.linspace(t_split, t_tip, 100)))


fa1, fb1 = flanks(t1)
fa2, fb2 = flanks(t2)
q1, q2 = T1(fa1[-1:])[0], T2(fa2[-1:])[0]
print(f"rho1 = {RHO1:.3f} mm, rho2 = {RHO2:.3f} mm, R* = {RHO1 * RHO2 / PATH:.3f} mm")
print(f"contact point Q = ({Q[0]:.4f}, {Q[1]:.4f}) | gear 1 flank point ({q1[0]:.4f}, {q1[1]:.4f}) | "
      f"gear 2 flank point ({q2[0]:.4f}, {q2[1]:.4f})")
assert np.hypot(*(q1 - Q)) < 1e-6 and np.hypot(*(q2 - Q)) < 1e-6, "the two flanks do not meet at Q"


def outline(T, fa, fb):
    lower = np.vstack((low_A, fa, fb[1:]))
    tip_ang = math.atan2(fb[-1, 1], fb[-1, 0])
    tip = R_TIP * np.array([[math.cos(a), math.sin(a)] for a in np.linspace(tip_ang, -tip_ang, 10)])
    return T(np.vstack((lower, tip[1:-1], mirror(lower)[::-1])))


fig, ax = plt.subplots(figsize=(8, 5))
for T, fa, fb, col, name in ((T1, fa1, fb1, "tab:blue", "gear 1 tooth"), (T2, fa2, fb2, "tab:red", "gear 2 tooth")):
    o = outline(T, fa, fb)
    ax.plot(o[:, 0], o[:, 1], color=col, lw=1.2, label=name)
ax.plot([Q[0]], [Q[1]], "k*", ms=12, label="contact point")
ax.set_aspect("equal")
ax.set_xlim(Q[0] - 9, Q[0] + 9)
ax.set_ylim(Q[1] - 7, Q[1] + 7)
ax.grid(alpha=0.3)
ax.legend()
plt.tight_layout()
plt.savefig(f"{JOB}_layout.png", dpi=150)
print(f"saved {JOB}_layout.png")
if LAYOUT:
    sys.exit(0)

# ---- Gmsh: two teeth with rims ----
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ


def build_gear(T, fa, fb):
    P = lambda arr: [occ.addPoint(x, y, 0) for x, y in T(np.asarray(arr))]
    pA, pFa, pFb = P(low_A), P(fa), P(fb[1:])
    uA, uFa, uFb = P(mirror(low_A)), P(mirror(fa)), P(mirror(fb[1:]))
    cen = P([[0.0, 0.0]])[0]
    ia = P([[R_IN * math.cos(-math.pi / Z), R_IN * math.sin(-math.pi / Z)]])[0]
    ib = P([[R_IN * math.cos(math.pi / Z), R_IN * math.sin(math.pi / Z)]])[0]
    cA, cFa, cFb = occ.addSpline(pA + [pFa[0]]), occ.addSpline(pFa), occ.addSpline([pFa[-1]] + pFb)
    dA, dFa, dFb = occ.addSpline(uA + [uFa[0]]), occ.addSpline(uFa), occ.addSpline([uFa[-1]] + uFb)
    tip = occ.addCircleArc(pFb[-1], cen, uFb[-1])
    side_a, side_b = occ.addLine(pA[0], ia), occ.addLine(uA[0], ib)
    arc_in = occ.addCircleArc(ia, cen, ib)
    loop = occ.addCurveLoop([cA, cFa, cFb, tip, -dFb, -dFa, -dA, side_b, -arc_in, -side_a])
    return occ.addPlaneSurface([loop]), [cFa, cFb], [arc_in, side_a, side_b]


surf1, flank1, fix1 = build_gear(T1, fa1, fb1)
surf2, flank2, fix2 = build_gear(T2, fa2, fb2)
occ.synchronize()
pg = {name: gmsh.model.addPhysicalGroup(1, curves, name=name)
      for name, curves in (("FLANK1", flank1), ("FIX1", fix1), ("FLANK2", flank2), ("FIX2", fix2))}

for opt in ("Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature", "Mesh.MeshSizeExtendFromBoundary"):
    gmsh.option.setNumber(opt, 0)
fld = gmsh.model.mesh.field
fld.add("Ball", 1)
for key, val in (("VIn", CONTACT_SIZE), ("VOut", FAR_SIZE), ("Radius", 0.15), ("Thickness", 3.0),
                 ("XCenter", Q[0]), ("YCenter", Q[1]), ("ZCenter", 0.0)):
    fld.setNumber(1, key, val)
fld.setAsBackgroundMesh(1)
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
    for i, n in enumerate(nd):                       # counter-clockwise corner order
        a, b, c = (xyz[int(t)] for t in n[:3])
        if (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]) < 0:
            nd[i] = n[[0, 2, 1, 5, 4, 3]]
    return el, nd


el1, nd1 = triangles(surf1)
el2, nd2 = triangles(surf2)
assert not (set(nd1.ravel()) & set(nd2.ravel())), "the two bodies share nodes"


def edge_map(el, nd):
    emap = {}
    for e, n in zip(el, nd):
        for k, (a, b) in enumerate(((n[0], n[1]), (n[1], n[2]), (n[2], n[0])), start=1):
            emap[frozenset((int(a), int(b)))] = (int(e), k)
    return emap


def surface_entries(curves, emap):
    out = []
    for curve in curves:
        types, tags, nodes = gmsh.model.mesh.getElements(1, curve)
        assert list(types) == [8], "expected 3-node line elements"
        for a, b, _mid in np.asarray(nodes[0], dtype=int).reshape(-1, 3):
            e, k = emap[frozenset((int(a), int(b)))]
            out.append((e, FACE_BASE + k))
    return out


slave = surface_entries(flank1, edge_map(el1, nd1))
master = surface_entries(flank2, edge_map(el2, nd2))
sets = {name: sorted(int(t) for t in gmsh.model.mesh.getNodesForPhysicalGroup(1, g)[0]) for name, g in pg.items()}
gmsh.finalize()
used = sorted(set(nd1.ravel().tolist()) | set(nd2.ravel().tolist()))
print(f"mesh: {len(used)} nodes, {len(el1)} + {len(el2)} triangles, {len(slave)} slave faces, {len(master)} master faces")


# ---- CalculiX deck ----
def write_set(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    for k in range(0, len(ids), 8):
        f.write(", ".join(str(i) for i in ids[k:k + 8]) + "\n")


phi = -DELTA / R_PITCH                      # clockwise rigid rotation of gear 1's rim
with open(f"{JOB}.inp", "w") as f:
    f.write("*NODE, NSET=NALL\n")
    for t in used:
        f.write(f"{t}, {xyz[t][0]:.8f}, {xyz[t][1]:.8f}, 0.0\n")
    for name, el, nd in (("E1", el1, nd1), ("E2", el2, nd2)):
        f.write(f"*ELEMENT, TYPE=CPE6, ELSET={name}\n")
        for e, n in zip(el, nd):
            f.write(f"{e}, " + ", ".join(str(int(t)) for t in n) + "\n")
    write_set(f, "FIX1", sets["FIX1"])
    write_set(f, "FIX2", sets["FIX2"])
    f.write(f"*MATERIAL, NAME=STEEL\n*ELASTIC\n{E}, {NU}\n")
    f.write("*SOLID SECTION, ELSET=E1, MATERIAL=STEEL\n*SOLID SECTION, ELSET=E2, MATERIAL=STEEL\n")
    f.write("*SURFACE, NAME=SLAVE_S, TYPE=ELEMENT\n")
    for e, face in slave:
        f.write(f"{e}, S{face}\n")
    f.write("*SURFACE, NAME=MASTER_S, TYPE=ELEMENT\n")
    for e, face in master:
        f.write(f"{e}, S{face}\n")
    f.write(f"*SURFACE INTERACTION, NAME=SI\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n{K_PEN}\n")
    f.write("*CONTACT PAIR, INTERACTION=SI, TYPE=NODE TO SURFACE\nSLAVE_S, MASTER_S\n")
    f.write("*STEP, INC=500\n*STATIC\n0.05, 1., 1.e-6, 0.1\n")
    f.write("*BOUNDARY\nFIX2, 1, 2\n")
    for n in sets["FIX1"]:
        x, y = xyz[n][0], xyz[n][1]
        f.write(f"{n}, 1, 1, {-phi * y:.10f}\n{n}, 2, 2, {phi * x:.10f}\n")
    f.write("*NODE FILE\nU\n*EL FILE\nS\n")
    f.write("*NODE PRINT, NSET=FIX1, TOTALS=ONLY\nRF\n*NODE PRINT, NSET=FIX2, TOTALS=ONLY\nRF\n*END STEP\n")

run = subprocess.run(["ccx", JOB], capture_output=True, text=True)
open(f"{JOB}.log", "w").write(run.stdout + run.stderr)
if run.returncode != 0 or "Job finished" not in run.stdout:
    print("".join(run.stdout.splitlines(True)[-25:]))
    sys.exit(f"ccx failed, see {JOB}.log")
print("ccx: job finished")


# ---- Results ----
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


S = read_frd(f"{JOB}.frd", "STRESS", 6)
f1, f2 = total_force(f"{JOB}.dat", "FIX1"), total_force(f"{JOB}.dat", "FIX2")
assert S and f1 and f2, "could not read the stresses or reaction forces"
w = math.hypot(f2[0], f2[1])
if w < 1e-6:
    sys.exit("No contact force: try a larger rim rotation as the third argument")
nvec = np.array(f2[:2]) / w
angle = math.degrees(math.atan2(abs(nvec[0]), abs(nvec[1])))
print(f"reaction on gear 1 ({f1[0]:.2f}, {f1[1]:.2f}) | gear 2 ({f2[0]:.2f}, {f2[1]:.2f}) N/mm")
print(f"contact force {w:.1f} N/mm, {angle:.2f} deg from the common tangent (line of action: {math.degrees(ALPHA):.1f})")

tvec = np.array([-nvec[1], nvec[0]])
rows = []
for n in sets["FLANK2"]:
    d = xyz[n][:2] - Q
    if n in S and math.hypot(*d) < 0.5:
        sxx, syy, _szz, sxy = S[n][:4]
        snn = nvec[0] ** 2 * sxx + nvec[1] ** 2 * syy + 2 * nvec[0] * nvec[1] * sxy
        rows.append((float(d @ tvec), -snn))
rows.sort()
s_arr, p_arr = np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
sm, pm = 0.5 * (s_arr[:-1] + s_arr[1:]), 0.5 * (p_arr[:-1] + p_arr[1:])
p_peak = pm.max()
inside = sm[pm > 0.1 * p_peak]
b_fe = 0.5 * (inside.max() - inside.min())
trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
integral = trap(pm, sm)

r_star = RHO1 * RHO2 / PATH
e_star = E / (2 * (1 - NU**2))
b_th = math.sqrt(4 * w * r_star / (math.pi * e_star))
p0_th = 2 * w / (math.pi * b_th)
err_p = 100 * (p_peak - p0_th) / p0_th
err_i = 100 * (integral - w) / w
print(f"Hertz for that load (R* = {r_star:.3f} mm): b = {b_th:.4f} mm | p0 = {p0_th:.1f} MPa")
print(f"FEA pair-averaged:                    b = {b_fe:.4f} mm (+/- element size) | p0 = {p_peak:.1f} MPa")
print(f"peak pressure error {err_p:+.2f} % | pressure integral vs contact force {err_i:+.2f} %")
print("PASS" if abs(err_p) < 5 and abs(err_i) < 3 and abs(angle - math.degrees(ALPHA)) < 2 else "CHECK: paste this output")

centre = 0.5 * (inside.max() + inside.min())
xs = np.linspace(-b_th, b_th, 200)
plt.figure(figsize=(7, 4))
plt.plot(centre + xs, p0_th * np.sqrt(1 - (xs / b_th) ** 2), label="Hertz")
plt.plot(sm, pm, ".", ms=4, label=f"FEA pair-averaged ({JOB})")
plt.xlim(centre - 2 * b_th, centre + 2 * b_th)
plt.xlabel("distance along the flank (mm)")
plt.ylabel("contact pressure (MPa)")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(f"{JOB}_pressure.png", dpi=150)
