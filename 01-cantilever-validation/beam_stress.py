import glob
import meshio
import numpy as np

f = sorted(glob.glob("beam*.vtu"))[-1]
m = meshio.read(f)
print("file:", f, "| point arrays:", list(m.point_data.keys()))

xyz = m.points
sxx = m.point_data["S"][:, 0]     # first component = sigma_xx (CalculiX order)


def mean_sxx(x_lo, x_hi, z):
    sel = (xyz[:, 0] >= x_lo) & (xyz[:, 0] <= x_hi) & (np.abs(xyz[:, 2] - z) < 1e-3)
    return sxx[sel].mean(), int(sel.sum())


F, L, B, H = 100.0, 200.0, 20.0, 10.0
I = B * H**3 / 12
theory = F * (L - 20.0) * (H / 2) / I
top, n_top = mean_sxx(19, 21, +H / 2)
bot, n_bot = mean_sxx(19, 21, -H / 2)
print(f"x = 20 mm, top surface:    {top:7.2f} MPa ({n_top} nodes)")
print(f"x = 20 mm, bottom surface: {bot:7.2f} MPa ({n_bot} nodes)")
print(f"theory: +/-{theory:.2f} MPa | error on top: {100 * (top - theory) / theory:+.2f} %")
near, n_near = mean_sxx(0, 1, +H / 2)
print(f"x = 0 to 1 mm, top (at the support): {near:.2f} MPa vs 60.00 MPa from theory")
