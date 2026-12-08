import math

# Units: mm, N, MPa
R1, R2 = 20.0, math.inf          # cylinder radius, flat block (infinite radius)
E, NU = 210000.0, 0.3
W = 200.0                        # line load, N per mm of length

R_star = 1.0 / (1.0 / R1 + (0.0 if math.isinf(R2) else 1.0 / R2))
E_star = 1.0 / (2.0 * (1.0 - NU**2) / E)        # same material on both bodies

b = math.sqrt(4.0 * W * R_star / (math.pi * E_star))   # contact half-width
p0 = 2.0 * W / (math.pi * b)                           # peak contact pressure
tau_max = 0.30 * p0                                    # max shear, below the surface
depth = 0.786 * b                                      # depth of max shear

print(f"equivalent radius R* = {R_star:.3f} mm")
print(f"equivalent modulus E* = {E_star:.1f} MPa")
print(f"contact half-width b = {b:.4f} mm")
print(f"peak pressure p0     = {p0:.1f} MPa")
print(f"max shear stress     = {tau_max:.1f} MPa at {depth:.4f} mm below the surface")
print()
print("pressure along the contact: p(x) = p0 * sqrt(1 - (x/b)^2)")
for frac in (0.0, 0.5, 0.9):
    print(f"  x = {frac * b:.4f} mm -> {p0 * math.sqrt(1 - frac**2):.1f} MPa")
