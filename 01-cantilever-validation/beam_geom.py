from build123d import *

L, B, H = 200, 20, 10   # length (X), width (Y), height (Z), mm

with BuildPart() as beam:
    Box(L, B, H, align=(Align.MIN, Align.CENTER, Align.CENTER))

assert beam.part.is_valid and len(beam.part.solids()) == 1
export_step(beam.part, "beam_cantilever.step")
print("beam volume:", beam.part.volume)   # expect 40000.0
