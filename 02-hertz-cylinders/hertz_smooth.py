# Reuse the readers and constants from hertz_profile.py (everything before its main loop)
exec(open("hertz_profile.py").read().split("jobs = sorted")[0])

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
print(f"{'job':>12} {'p0 Hertz':>9} {'raw max':>8} {'err %':>7} {'pair-avg max':>12} {'err %':>7} {'integral err %':>14}")
last = None
for inp in sorted(glob.glob("hertz_*um.inp"), key=lambda p: -int(re.findall(r"hertz_(\d+)um", p)[0])):
    job = inp[:-4]
    xyz, top = read_nodes_and_set(inp, "BLKTOP")
    S = read_frd(job + ".frd", "STRESS", 6)
    force = last_total_force(job + ".dat")
    W = 2 * abs(force[1])
    b = math.sqrt(4 * W * R / (math.pi * E_STAR))
    p0 = 2 * W / (math.pi * b)
    pts = sorted((xyz[n][0], -S[n][1]) for n in top if n in S)
    x = np.array([t[0] for t in pts])
    p = np.array([t[1] for t in pts])
    xm, pm = 0.5 * (x[:-1] + x[1:]), 0.5 * (p[:-1] + p[1:])
    integral = trap(pm, xm)                       # half model carries W / 2
    print(f"{job:>12} {p0:9.1f} {p.max():8.1f} {100 * (p.max() - p0) / p0:+7.2f} "
          f"{pm.max():12.1f} {100 * (pm.max() - p0) / p0:+7.2f} {100 * (integral - W / 2) / (W / 2):+14.2f}")
    last = (job, xm, pm, b, p0)

job, xm, pm, b, p0 = last
xs = np.linspace(0, b, 200)
plt.figure(figsize=(7, 4))
plt.plot(xs, p0 * np.sqrt(1 - (xs / b) ** 2), label="Hertz")
plt.plot(xm, pm, ".", ms=4, label=f"FEA pair-averaged ({job})")
plt.xlim(0, 1.3 * b)
plt.xlabel("x (mm)")
plt.ylabel("contact pressure (MPa)")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("hertz_pressure_smoothed.png", dpi=150)
print("saved hertz_pressure_smoothed.png")
