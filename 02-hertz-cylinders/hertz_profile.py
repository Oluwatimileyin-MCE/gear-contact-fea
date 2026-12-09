import glob
import math
import re

import numpy as np

R, E, NU = 20.0, 210000.0, 0.3
E_STAR = E / (2 * (1 - NU**2))


def read_nodes_and_set(inp, setname):
    xyz, members, mode = {}, [], None
    for line in open(inp):
        s = line.strip()
        if s.startswith("*"):
            up = s.upper()
            if up.startswith("*NODE,") or up == "*NODE":
                mode = "node"
            elif up.startswith("*NSET") and f"NSET={setname}" in up.replace(" ", ""):
                mode = "set"
            else:
                mode = None
            continue
        if mode == "node" and s:
            p = s.split(",")
            xyz[int(p[0])] = (float(p[1]), float(p[2]))
        elif mode == "set" and s:
            members += [int(v) for v in s.split(",") if v.strip()]
    return xyz, members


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


def last_total_force(dat, setname="CYLTOP"):
    lines, force = open(dat).read().splitlines(), None
    for i, line in enumerate(lines):
        if "total force" in line and setname in line.upper():
            for nxt in lines[i + 1:i + 4]:
                if len(nxt.split()) == 3:
                    force = [float(v) for v in nxt.split()]
                    break
    return force


jobs = sorted(glob.glob("hertz_*um.inp"), key=lambda p: -int(re.findall(r"hertz_(\d+)um", p)[0]))
print(f"{'job':>12} {'W N/mm':>8} {'p0 Hertz':>9} {'max node':>9} {'err %':>7} "
      f"{'centre node':>11} {'err %':>7} {'rms err %':>9}")
last = None
for inp in jobs:
    job = inp[:-4]
    try:
        xyz, top = read_nodes_and_set(inp, "BLKTOP")
        S = read_frd(job + ".frd", "STRESS", 6)
        force = last_total_force(job + ".dat")
        assert S and force
    except Exception as err:
        print(f"{job:>12}: skipped ({err})")
        continue
    W = 2 * abs(force[1])
    b = math.sqrt(4 * W * R / (math.pi * E_STAR))
    p0 = 2 * W / (math.pi * b)
    pts = sorted((xyz[n][0], -S[n][1]) for n in top if n in S)
    x = np.array([t[0] for t in pts])
    p = np.array([t[1] for t in pts])
    centre = p[np.argmin(np.abs(x))]
    inner = x <= 0.9 * b
    hertz = p0 * np.sqrt(np.clip(1 - (x / b) ** 2, 0, None))
    rms = 100 * np.sqrt(np.mean((p[inner] - hertz[inner]) ** 2)) / p0 if inner.sum() > 2 else float("nan")
    print(f"{job:>12} {W:8.1f} {p0:9.1f} {p.max():9.1f} {100 * (p.max() - p0) / p0:+7.2f} "
          f"{centre:11.1f} {100 * (centre - p0) / p0:+7.2f} {rms:9.2f}")
    last = (job, x, p, b, p0)

if last:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: skipping the plot")
    else:
        job, x, p, b, p0 = last
        xs = np.linspace(0, b, 200)
        plt.figure(figsize=(7, 4))
        plt.plot(xs, p0 * np.sqrt(1 - (xs / b) ** 2), label="Hertz")
        plt.plot(x, p, ".", ms=4, label=f"FEA nodal pressure ({job})")
        plt.xlim(0, 1.3 * b)
        plt.xlabel("x (mm)")
        plt.ylabel("contact pressure (MPa)")
        plt.legend()
        plt.grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig("hertz_pressure_profile.png", dpi=150)
        print("saved hertz_pressure_profile.png")
