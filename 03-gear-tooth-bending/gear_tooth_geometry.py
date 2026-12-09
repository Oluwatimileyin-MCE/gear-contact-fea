import math

import numpy as np

# ---- Gear definition (mm) ----
M, Z, ALPHA_DEG = 3.0, 20, 20.0
ALPHA = math.radians(ALPHA_DEG)
R_PITCH = M * Z / 2
R_BASE = R_PITCH * math.cos(ALPHA)
R_TIP = R_PITCH + M
R_ROOT = R_PITCH - 1.25 * M
RHO_F = 0.38 * M            # root fillet radius (typical rack-cutter tip radius)


def inv(a):
    return math.tan(a) - a


def involute_flank(n=40):
    """Right-hand flank (below the tooth axis), from the base circle to the tip circle."""
    t_tip = math.sqrt((R_TIP / R_BASE) ** 2 - 1)
    t = t_tip * np.sqrt(np.linspace(0, 1, n))   # uniform spacing along the curve
    x = R_BASE * (np.cos(t) + t * np.sin(t))
    y = R_BASE * (np.sin(t) - t * np.cos(t))
    theta0 = -math.pi / (2 * Z) - inv(ALPHA)       # puts the flank at -pi/2z on the pitch circle
    c, s = math.cos(theta0), math.sin(theta0)
    return np.column_stack((c * x - s * y, s * x + c * y)), theta0


def root_fillet(theta0, n=10):
    """Arc of radius RHO_F tangent to the root circle and to the radial line at angle theta0."""
    rc = R_ROOT + RHO_F                              # centre sits RHO_F outside the root circle
    delta = math.asin(RHO_F / rc)                    # ...and RHO_F away from the radial line
    th_c = theta0 - delta
    cx, cy = rc * math.cos(th_c), rc * math.sin(th_c)
    p1 = np.array([R_ROOT * math.cos(th_c), R_ROOT * math.sin(th_c)])   # tangent point, root circle
    d = np.array([math.cos(theta0), math.sin(theta0)])
    foot = np.dot([cx, cy], d) * d                                       # tangent point, radial line
    a1 = math.atan2(p1[1] - cy, p1[0] - cx)
    a2 = math.atan2(foot[1] - cy, foot[0] - cx)
    if a2 - a1 > math.pi:
        a2 -= 2 * math.pi
    if a2 - a1 < -math.pi:
        a2 += 2 * math.pi
    angs = np.linspace(a1, a2, n)
    return np.column_stack((cx + RHO_F * np.cos(angs), cy + RHO_F * np.sin(angs))), th_c


def tooth_outline(n_flank=40, n_arc=12, n_fillet=10):
    """One tooth sector, counter-clockwise from the gap centre (-pi/z) to the next gap centre (+pi/z).
    Root circle -> fillet -> straight line -> involute -> tip arc -> and back down the mirror image."""
    flank, theta0 = involute_flank(n_flank)
    fillet, th_c = root_fillet(theta0, n_fillet)
    root_a = R_ROOT * np.array([[math.cos(a), math.sin(a)]
                                for a in np.linspace(-math.pi / Z, th_c, n_arc)])
    lower = np.vstack((root_a, fillet[1:], flank))
    tip_ang = math.atan2(flank[-1, 1], flank[-1, 0])
    tip = R_TIP * np.array([[math.cos(a), math.sin(a)] for a in np.linspace(tip_ang, -tip_ang, n_arc)])
    upper = lower * np.array([1, -1])
    return np.vstack((lower, tip[1:-1], upper[::-1])), flank, fillet


if __name__ == "__main__":
    outline, flank, fillet = tooth_outline()

    # ---- Geometry checks ----
    rad = np.hypot(flank[:, 0], flank[:, 1])
    ang = np.array([math.atan2(y, x) for x, y in flank])
    thickness = 2 * R_PITCH * abs(np.interp(R_PITCH, rad, ang))   # at the exact pitch radius
    seg = np.hypot(*np.diff(outline, axis=0).T)
    print(f"pitch radius {R_PITCH:.3f} | base {R_BASE:.3f} | tip {R_TIP:.3f} | root {R_ROOT:.3f} mm")
    print(f"tooth thickness on the pitch circle: {thickness:.3f} mm (theory pi*m/2 = {math.pi * M / 2:.3f})")
    print(f"tip land width: {2 * R_TIP * abs(math.atan2(flank[-1, 1], flank[-1, 0])):.3f} mm")
    print(f"root fillet radius {RHO_F:.2f} mm, from r = {np.hypot(*fillet[0]):.3f} to r = {np.hypot(*fillet[-1]):.3f} mm")
    print(f"outline: {len(outline)} points, longest segment {seg.max():.3f} mm, shortest {seg.min():.4f} mm")

    # ---- Lewis hand calculation ----
    FN, FACE = 1000.0, 10.0         # normal load at the tip (N), face width (mm)
    alpha_tip = math.acos(R_BASE / R_TIP)
    wt = FN * math.cos(alpha_tip)
    wr = FN * math.sin(alpha_tip)
    Y = 0.322                        # Lewis form factor, 20 teeth, 20 deg (textbook table value: verify it)
    sigma = wt / (FACE * M * Y)
    print(f"load angle at the tip: {math.degrees(alpha_tip):.2f} deg | tangential {wt:.1f} N | radial {wr:.1f} N")
    print(f"Lewis bending stress at the root: {sigma:.1f} MPa (Y = {Y}, no stress concentration)")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(1, 2, figsize=(10, 5))
    for ax in axs:
        ax.plot(outline[:, 0], outline[:, 1], "-o", ms=2, lw=1.2)
        for r in (R_ROOT, R_BASE, R_PITCH, R_TIP):
            a = np.linspace(-math.pi / Z, math.pi / Z, 100)
            ax.plot(r * np.cos(a), r * np.sin(a), ":", lw=0.8, color="gray")
        ax.set_aspect("equal")
        ax.grid(alpha=0.3)
    axs[0].set_title(f"m={M:g}, z={Z}, {ALPHA_DEG:g} deg: one tooth")
    axs[1].set_xlim(25.5, 29.5)
    axs[1].set_ylim(-4.6, -1.6)
    axs[1].set_title("root fillet (zoom)")
    plt.tight_layout()
    plt.savefig("tooth_outline.png", dpi=150)
    print("saved tooth_outline.png")
