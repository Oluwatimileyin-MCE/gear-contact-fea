import math
import sys

import numpy as np

from gear_tooth_geometry import M, R_BASE, R_TIP, involute_flank, root_fillet

# Same load case as tooth_sim.py (N per mm of face width)
FN, FACE = 1000.0, 10.0
LOAD = FN / FACE
peak_t = float(sys.argv[1]) if len(sys.argv) > 1 else 173.1   # FEA max tension, loaded root (MPa)
peak_c = float(sys.argv[2]) if len(sys.argv) > 2 else 214.0   # FEA max compression, opposite root (MPa)

flank, theta0 = involute_flank(30)
px, py = flank[-1]                                   # load point: tip corner of the loaded flank
t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
d0 = np.array([-math.sin(t_tip), math.cos(t_tip)])
c, s = math.cos(theta0), math.sin(theta0)
FX, FY = LOAD * np.array([c * d0[0] - s * d0[1], s * d0[0] + c * d0[1]])
print(f"load point ({px:.3f}, {py:.3f}) mm | force ({FX:.2f}, {FY:.2f}) N/mm")

# Section at x = xs through the surface points (xs, -ya) and (xs, +ya):
#   sigma_x(y) = FX / t + b * y,  b = (py*FX - (px - xs)*FY) / I,  t = 2 ya,  I = t^3 / 12
fillet, _ = root_fillet(theta0, 2000)
d = np.gradient(fillet, axis=0)
ang = np.degrees(np.arctan2(np.abs(d[:, 1]), np.abs(d[:, 0])))
i = int(np.argmin(np.abs(ang - 30.0)))
x_wall = fillet[-1, 0] + 0.4
sections = [
    ("30 deg tangent point", fillet[i, 0], abs(fillet[i, 1])),
    ("fillet/wall junction", fillet[-1, 0], abs(fillet[-1, 1])),
    ("wall, 0.4 mm further", x_wall, abs(x_wall * math.tan(theta0))),
]
print(f"{'section':>22} {'x mm':>7} {'t mm':>6} {'nom. tension':>13} {'nom. compr.':>12} {'Kt tension':>11} {'Kt compr.':>10}")
for name, xs, ya in sections:
    t = 2 * ya
    I = t**3 / 12
    a = FX / t
    b = (py * FX - (px - xs) * FY) / I
    ten, com = a + b * (-ya), a + b * ya        # loaded side is y < 0
    print(f"{name:>22} {xs:7.3f} {t:6.3f} {ten:13.1f} {com:12.1f} {peak_t / ten:11.2f} {peak_c / abs(com):10.2f}")

alpha_tip = math.acos(R_BASE / R_TIP)
print(f"FEA peaks used: tension {peak_t} MPa, compression {peak_c} MPa | Lewis (tabulated Y) {FN * math.cos(alpha_tip) / (FACE * M * 0.322):.1f} MPa")
