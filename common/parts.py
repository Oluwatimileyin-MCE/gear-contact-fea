from build123d import *


def drilled_bracket(length=80, width=30, thickness=6, hole_dia=8, hole_offset=15):
    """Flat plate with two through holes. All dimensions in mm."""
    with BuildPart() as bracket:
        Box(length, width, thickness)
        with Locations((-length / 2 + hole_offset, 0), (length / 2 - hole_offset, 0)):
            Cylinder(hole_dia / 2, thickness * 2, mode=Mode.SUBTRACT)
    return bracket.part


def l_bracket(leg_a=60, leg_b=40, width=25, thickness=5, inner_radius=3):
    """L-bracket: a base leg along X and an upright leg along Z, with a filleted bend."""
    with BuildPart() as lb:
        Box(leg_a, width, thickness, align=(Align.MIN, Align.CENTER, Align.MIN))
        Box(thickness, width, leg_b, align=(Align.MIN, Align.CENTER, Align.MIN))

        tol = 0.01
        bend_edges = lb.edges().filter_by(Axis.Y)

        inner = bend_edges.filter_by_position(Axis.X, thickness - tol, thickness + tol)
        inner = inner.filter_by_position(Axis.Z, thickness - tol, thickness + tol)
        outer = bend_edges.filter_by_position(Axis.X, -tol, tol)
        outer = outer.filter_by_position(Axis.Z, -tol, tol)
        assert len(inner) == 1 and len(outer) == 1, "bend edges not found"

        fillet(inner, radius=inner_radius)
        fillet(outer, radius=inner_radius + thickness)
    return lb.part


def flanged_hub(hub_od=40, hub_height=30, flange_od=100, flange_thickness=10,
                bore_dia=20, bolt_circle_dia=80, bolt_count=6, bolt_dia=9):
    """Round flange with a raised hub, centre bore and a bolt circle. Dimensions in mm.
    hub_height is the total height from the flange underside to the top of the hub."""
    assert hub_height > flange_thickness, "hub must be taller than the flange"
    assert bolt_circle_dia / 2 - bolt_dia / 2 > hub_od / 2, "bolt holes would cut into the hub"
    assert bolt_circle_dia / 2 + bolt_dia / 2 < flange_od / 2, "bolt holes would break out of the flange"
    with BuildPart() as hub:
        Cylinder(flange_od / 2, flange_thickness, align=(Align.CENTER, Align.CENTER, Align.MIN))
        Cylinder(hub_od / 2, hub_height, align=(Align.CENTER, Align.CENTER, Align.MIN))
        Cylinder(bore_dia / 2, hub_height * 2, mode=Mode.SUBTRACT)
        with PolarLocations(bolt_circle_dia / 2, bolt_count):
            Cylinder(bolt_dia / 2, flange_thickness * 2, mode=Mode.SUBTRACT)
    return hub.part


def mounting_plate(length=120, width=80, thickness=5, hole_dia=6,
                   x_spacing=30, y_spacing=25, x_count=4, y_count=3):
    """Rectangular plate with a centred grid of through holes. Dimensions in mm."""
    assert (x_count - 1) * x_spacing / 2 + hole_dia / 2 < length / 2, "holes break out along X"
    assert (y_count - 1) * y_spacing / 2 + hole_dia / 2 < width / 2, "holes break out along Y"
    assert x_spacing > hole_dia and y_spacing > hole_dia, "holes overlap"
    with BuildPart() as plate:
        Box(length, width, thickness)
        with GridLocations(x_spacing, y_spacing, x_count, y_count):
            Cylinder(hole_dia / 2, thickness * 2, mode=Mode.SUBTRACT)
    return plate.part


def enclosure(length=80, width=50, height=30, wall=2.5, lid_thickness=2.5,
              lip_height=3, lip_wall=1.5, clearance=0.3):
    """Two-part enclosure: open-top base and a lid with an inner lip. Returns (base, lid).
    The lid is modelled flat, lip pointing up, as it would sit on a print bed."""
    assert 2 * wall < min(length, width), "walls leave no cavity"
    assert clearance >= 0, "clearance cannot be negative"
    lip_l = length - 2 * wall - 2 * clearance   # lip outer size = cavity size minus clearance
    lip_w = width - 2 * wall - 2 * clearance
    assert 2 * lip_wall < min(lip_l, lip_w), "lip walls leave no opening"

    with BuildPart() as base:
        Box(length, width, height, align=(Align.CENTER, Align.CENTER, Align.MIN))
        with Locations((0, 0, wall)):
            Box(length - 2 * wall, width - 2 * wall, height,
                align=(Align.CENTER, Align.CENTER, Align.MIN), mode=Mode.SUBTRACT)

    with BuildPart() as lid:
        Box(length, width, lid_thickness, align=(Align.CENTER, Align.CENTER, Align.MIN))
        with Locations((0, 0, lid_thickness)):
            Box(lip_l, lip_w, lip_height, align=(Align.CENTER, Align.CENTER, Align.MIN))
            Box(lip_l - 2 * lip_wall, lip_w - 2 * lip_wall, lip_height * 2,
                align=(Align.CENTER, Align.CENTER, Align.MIN), mode=Mode.SUBTRACT)
    return base.part, lid.part
