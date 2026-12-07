import subprocess
import numpy as np
import gmsh

# ---- Units: mm, N, MPa, tonne/mm^3 (never mix) ----
L, B, H = 200.0, 20.0, 10.0
FORCE = 100.0                      # N, total, downward (-Z)
E, NU, RHO = 210000.0, 0.3, 7.85e-9
MESH_SIZE = 2.5
JOB = "beam"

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
gmsh.model.mesh.setOrder(2)          # quadratic tetrahedra (10 nodes)

node_tags, node_xyz, _ = gmsh.model.mesh.getNodes()
node_xyz = np.asarray(node_xyz).reshape(-1, 3)
elem_tags, elem_nodes = gmsh.model.mesh.getElementsByType(11)   # 11 = 10-node tet
elem_nodes = np.asarray(elem_nodes).reshape(-1, 10)
fixed_nodes, _ = gmsh.model.mesh.getNodesForPhysicalGroup(2, pg_fixed)
tip_nodes, _ = gmsh.model.mesh.getNodesForPhysicalGroup(2, pg_tip)
gmsh.finalize()

print(f"mesh: {len(node_tags)} nodes, {len(elem_tags)} tets, "
      f"{len(fixed_nodes)} fixed nodes, {len(tip_nodes)} tip nodes")


# ---- 2. Write the CalculiX input deck ----
def write_set(f, name, ids):
    f.write(f"*NSET, NSET={name}\n")
    ids = [int(i) for i in ids]
    for k in range(0, len(ids), 8):
        f.write(", ".join(str(i) for i in ids[k:k + 8]) + "\n")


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
    f.write("*BOUNDARY\nFIXED, 1, 3\n")
    f.write("*STEP\n*STATIC\n")
    f.write("*CLOAD\n")
    f.write(f"TIP, 3, {-FORCE / len(tip_nodes):.8f}\n")   # force per node = total / nodes
    f.write("*NODE FILE\nU\n*EL FILE\nS\n")
    f.write("*NODE PRINT, NSET=TIP\nU\n")
    f.write("*END STEP\n")

# ---- 3. Solve ----
run = subprocess.run(["ccx", JOB], capture_output=True, text=True)
open(f"{JOB}.log", "w").write(run.stdout + run.stderr)
assert run.returncode == 0 and "Job finished" in run.stdout, \
    f"ccx failed, see {JOB}.log"
print("ccx: job finished")

# ---- 4. Read tip displacement from the .dat file ----
uz, reading = [], False
for line in open(f"{JOB}.dat"):
    if "displacements" in line:
        reading = True
        continue
    if reading:
        cols = line.split()
        if len(cols) == 4:
            uz.append(float(cols[3]))
        elif uz and not cols:
            break

tip_defl = -np.mean(uz)                 # downward deflection, positive number
I = B * H**3 / 12
theory = FORCE * L**3 / (3 * E * I)
err = 100 * (tip_defl - theory) / theory
print(f"tip deflection: FEA {tip_defl:.4f} mm | theory {theory:.4f} mm | error {err:+.2f} %")
print("PASS" if abs(err) < 5 else "FAIL: check units, loads, constraints")
