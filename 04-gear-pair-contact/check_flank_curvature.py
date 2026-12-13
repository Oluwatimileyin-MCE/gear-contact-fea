import math
import os
import sys

import gmsh
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "03-gear-tooth-bending"))
from gear_tooth_geometry import ALPHA, R_BASE, R_TIP, Z, inv

theta0 = -math.pi / (2 * Z) - inv(ALPHA)


def involute(t):
    x = R_BASE * (np.cos(t) + t * np.sin(t))
    y = R_BASE * (np.sin(t) - t * np.cos(t))
    c, s = math.cos(theta0), math.sin(theta0)
    return np.column_stack((c * x - s * y, s * x + c * y))


t_p = math.tan(ALPHA)
t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
k_exact = 1.0 / (R_BASE * t_p)
print(f"exact curvature at the pitch point: {k_exact:.5f} 1/mm (radius {1 / k_exact:.3f} mm)")
print(f"{'points':>7} {'end of flank A':>15} {'err %':>7} {'start of flank B':>17} {'err %':>7}")

for n in (14, 40, 120):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    pa = [occ.addPoint(x, y, 0) for x, y in involute(t_p * np.sqrt(np.linspace(0, 1, n)))]
    pb = [occ.addPoint(x, y, 0) for x, y in involute(np.linspace(t_p, t_tip, n - 2))]
    ca, cb = occ.addSpline(pa), occ.addSpline(pb)
    occ.synchronize()
    lo_a, hi_a = gmsh.model.getParametrizationBounds(1, ca)
    lo_b, hi_b = gmsh.model.getParametrizationBounds(1, cb)
    ka = gmsh.model.getCurvature(1, ca, [hi_a[0]])[0]
    kb = gmsh.model.getCurvature(1, cb, [lo_b[0]])[0]
    print(f"{n:7d} {ka:15.5f} {100 * (ka - k_exact) / k_exact:+7.1f} {kb:17.5f} {100 * (kb - k_exact) / k_exact:+7.1f}")
    gmsh.finalize()
