import math

# Two identical spur gears (mm, N, MPa)
M, Z, ALPHA = 3.0, 20, math.radians(20.0)
E, NU = 210000.0, 0.3
FN, FACE = 1000.0, 10.0               # normal load between the teeth (N) and face width (mm)

r = M * Z / 2
rb = r * math.cos(ALPHA)
ra = r + M
C = 2 * r                             # centre distance
path = C * math.sin(ALPHA)            # rho1 + rho2 at every contact point
e_star = E / (2 * (1 - NU**2))        # same material on both gears
w = FN / FACE                         # line load, N per mm of face width

rho_tip = math.sqrt(ra**2 - rb**2)    # radius of curvature at the tip of one gear
print(f"centre distance {C:.1f} mm | rho1 + rho2 = {path:.3f} mm | tip radius of curvature {rho_tip:.3f} mm")
print(f"contact path runs from rho1 = {path - rho_tip:.3f} to {rho_tip:.3f} mm (pitch point at {path / 2:.3f} mm)")
print(f"line load w = {w:.0f} N/mm, E* = {e_star:.0f} MPa\n")
print(f"{'position':>16} {'rho1':>7} {'rho2':>7} {'R*':>6} {'b mm':>7} {'p0 MPa':>8}")
for name, rho1 in (("start (tip of 2)", path - rho_tip), ("", 6.0), ("pitch point", path / 2), ("", path - 6.0), ("end (tip of 1)", rho_tip)):
    rho2 = path - rho1
    rs = rho1 * rho2 / (rho1 + rho2)
    b = math.sqrt(4 * w * rs / (math.pi * e_star))
    p0 = 2 * w / (math.pi * b)
    print(f"{name:>16} {rho1:7.3f} {rho2:7.3f} {rs:6.3f} {b:7.4f} {p0:8.1f}")
