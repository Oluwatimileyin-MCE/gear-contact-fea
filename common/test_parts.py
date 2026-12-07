import math
from build123d import export_step
from parts import drilled_bracket, l_bracket


def check(name, part, expected_volume=None):
    assert part.is_valid, f"{name}: shape is not valid"
    assert len(part.solids()) == 1, f"{name}: not exactly one solid"
    assert part.volume > 0, f"{name}: volume is not positive"
    if expected_volume is not None:
        assert math.isclose(part.volume, expected_volume, rel_tol=1e-5), (
            f"{name}: volume {part.volume} differs from expected {expected_volume}"
        )
    print(f"{name}: OK, volume = {part.volume:.3f} mm^3")


# Part 1: drilled bracket (80 x 30 x 6, two 8 mm holes)
bracket = drilled_bracket()
check("drilled_bracket", bracket, 80 * 30 * 6 - 2 * math.pi * 4**2 * 6)
export_step(bracket, "drilled_bracket.step")

# Part 2: L-bracket (legs 60 and 40, width 25, thickness 5, inner radius 3)
# Profile area = plain L minus the outer fillet corner plus the inner fillet fill
k = 1 - math.pi / 4
area = 60 * 5 + (40 - 5) * 5 + k * (3**2 - 8**2)
lb = l_bracket()
check("l_bracket", lb, area * 25)
export_step(lb, "l_bracket.step")


# Part 3: flanged hub (flange 100 x 10, hub 40 OD x 30 tall, 20 bore, 6 x 9 mm holes on an 80 mm circle)
from parts import flanged_hub

hub = flanged_hub()
expected = math.pi * (50**2 * 10 + 20**2 * (30 - 10) - 10**2 * 30 - 6 * 4.5**2 * 10)
check("flanged_hub", hub, expected)
export_step(hub, "flanged_hub.step")


# Part 4: mounting plate (120 x 80 x 5, 4 x 3 grid of 6 mm holes)
from parts import mounting_plate

plate = mounting_plate()
check("mounting_plate", plate, 120 * 80 * 5 - 12 * math.pi * 3**2 * 5)
export_step(plate, "mounting_plate.step")


# Part 5: enclosure (80 x 50 x 30, wall 2.5, lid 2.5, lip 3 high x 1.5 thick, clearance 0.3)
from parts import enclosure

enc_base, enc_lid = enclosure()
L, W, H, t = 80, 50, 30, 2.5
check("enclosure_base", enc_base, L * W * H - (L - 2 * t) * (W - 2 * t) * (H - t))
lip_l, lip_w = L - 2 * t - 0.6, W - 2 * t - 0.6
check("enclosure_lid", enc_lid, L * W * 2.5 + (lip_l * lip_w - (lip_l - 3) * (lip_w - 3)) * 3)
export_step(enc_base, "enclosure_base.step")
export_step(enc_lid, "enclosure_lid.step")
