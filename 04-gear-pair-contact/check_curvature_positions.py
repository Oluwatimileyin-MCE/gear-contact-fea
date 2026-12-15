import math
import os
import sys

import gmsh
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "03-gear-tooth-bending"))
from gear_tooth_geometry import ALPHA, R_BASE, R_TIP, Z, inv

theta0 = -math.pi / (2 * Z) - inv(ALPHA)


def involute(t):
    t = np.asarray(t, dtype=float)
    x = R_BASE * (np.cos(t) + t * np.sin(t))
    y = R_BASE * (np.sin(t) - t * np.cos(t))
    c, s = math.cos(theta0), math.sin(theta0)
    return np.column_stack((c * x - s * y, s * x + c * y))


t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
print(f"{'rho mm':>7} {'points a/b':>10} {'exact 1/rho':>12} {'end of flank a':>15} {'err %':>7} {'start of flank b':>17} {'err %':>7}")
for rho in (4.0, 6.0, 10.261, 14.521, 16.521):
    t_s = rho / R_BASE
    k_exact = 1.0 / rho
    for na, nb in ((14, 12), (120, 100)):
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        pa = [occ.addPoint(x, y, 0) for x, y in involute(t_s * np.sqrt(np.linspace(0, 1, na)))]
        pb = [occ.addPoint(x, y, 0) for x, y in involute(np.linspace(t_s, t_tip, nb))]
        ca, cb = occ.addSpline(pa), occ.addSpline(pb)
        occ.synchronize()
        lo_a, hi_a = gmsh.model.getParametrizationBounds(1, ca)
        lo_b, hi_b = gmsh.model.getParametrizationBounds(1, cb)
        ka = gmsh.model.getCurvature(1, ca, [hi_a[0]])[0]
        kb = gmsh.model.getCurvature(1, cb, [lo_b[0]])[0]
        print(f"{rho:7.3f} {na:>4}/{nb:<5} {k_exact:12.5f} {ka:15.5f} {100 * (ka - k_exact) / k_exact:+7.1f} "
              f"{kb:17.5f} {100 * (kb - k_exact) / k_exact:+7.1f}")
        gmsh.finalize()
