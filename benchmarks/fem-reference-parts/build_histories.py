"""Public benchmark parts for the native trivariate route. Dimensions in mm, stacking axis z.

Sources and every difference from the source geometry are listed in README.md.
"""
from part import Part

def lug_half():
    """Abaqus connecting lug, half y <= 0 (the full load is recovered by superposition)."""
    p = Part('abaqus_lug_half'); p.poly('', 0, 20, [(0, -25), (100, -25, 100, 0), (125, 0), (0, 0)]); p.cyl('cut', 100, 0, 0, 15, 20); p.write()
def lug():
    p = Part('abaqus_lug'); p.poly('', 0, 20, [(0, -25), (100, -25, 100, 0), (125, 0, 100, 0), (100, 25), (0, 25)]); p.cyl('cut', 100, 0, 0, 15, 20); p.write()
def corner():
    """Ansys corner bracket, inches converted to mm."""
    f = lambda v: round(v*25.4, 6)
    p = Part('ansys_corner_bracket')
    p.poly('', 0, f(.5), [(0, f(-1)), (f(4), f(-1)), (f(4), f(-3), f(5), f(-3)), (f(5), f(-4), f(5), f(-3)), (f(6), f(-3)), (f(6), f(1)), (0, f(1), 0, 0), (f(-1), 0, 0, 0)])
    p.cyl('cut', 0, 0, 0, f(.4), f(.5)); p.cyl('cut', f(5), f(-3), 0, f(.4), f(.5)); p.finish('fillet', f(.4), [[f(4), f(-1), f(.25)]]); p.write()
def shaft():
    """CalculiX stepped hollow shaft."""
    p = Part('calculix_stepped_shaft'); p.cyl('', 0, 0, 0, 50, 100); p.cyl('join', 0, 0, 100, 25, 100); p.cyl('cut', 0, 0, 0, 10, 200); p.finish('fillet', 5, [[25, 0, 100]]); p.write()
def bridge():
    p = Part('hexme_bridge'); p.box('', 0, 0, 0, 5, 10, 5); p.cyl('cut', 0, 5, 0, 2.5, 5); p.write()
def flange():
    """MAMBO M1: round flange. Four of the eight holes, plain round boss."""
    p = Part('mambo_m1_flange'); p.cyl('', 0, 0, 0, 60, 20); p.cyl('join', 0, 0, 20, 30, 20)
    for x, y in ((50, 0), (0, 50), (-50, 0), (0, -50)): p.cyl('cut', x, y, 0, 5, 20)
    p.cyl('cut', 0, 0, 0, 12.5, 20); p.cyl('cut', 0, 0, 20, 17.5, 20); p.write()
def clevis():
    """MAMBO S8: split fork on a tube, without its 5 mm rounds."""
    p = Part('mambo_s8_fork'); p.cyl('', 0, 0, 0, 37.5, 64)
    for s in (-1, 1):
        p.box('join', -32 if s < 0 else 22, 19, 13, 10, 39, 38); p.box('join', -32 if s < 0 else 12.5, 53, 13, 19.5, 10, 38); p.box('join', -47 if s < 0 else 30, -13, 27, 17, 45, 10)
    p.cyl('cut', 0, 0, 0, 25, 64); p.write()
def lever():
    """MAMBO S22: double-eye lever, without its oblique rib and small rounds, solid web between the eyes."""
    p = Part('mambo_s22_lever'); p.box('', -60, 0, 0, 60, 12, 13); p.box('join', -60, 37, 0, 60, 12, 13); p.box('join', -60, 0, 13, 60, 90, 12)
    p.box('join', -60, 72, 13, 60, 36, 36); p.cyl('join', -60, 90, 13, 18, 36); p.cyl('join', 0, 90, 13, 18, 36); p.box('join', -60, 36, 25, 12, 36, 24)
    p.box('cut', -39.21531, 84, 25, 18.4307, 24, 24)
    p.cyl('cut', -60, 90, 13, 9, 36); p.cyl('cut', 0, 90, 13, 9, 36)
    p.poly('cut', 13, 12, [(-31, 17), (-22, 17, -22, 25), (-14, 25, -22, 25), (-22, 33), (-31, 33, -31, 25), (-39, 25, -31, 25)]); p.write()
def rod():
    """MAMBO S9: two of the three eyes, web edges cross the eyes instead of being tangent to them."""
    p = Part('mambo_s9_rod'); p.cyl('', 0, 0, 0, 75, 94); p.poly('join', 37, 20, [(0, -60), (200, -45), (200, 45), (0, 60)]); p.cyl('join', 200, 0, 0, 55, 94)
    p.cyl('cut', 0, 0, 0, 44, 94); p.cyl('cut', 200, 0, 0, 36, 94); p.write()
def plate():
    """MAMBO S1: rounded base plate alone, square lower-left corner."""
    p = Part('mambo_s1_plate'); p.poly('', 0, 16, [(-37.5, 0), (-37.5, -37.5), (100, -37.5), (100, 40, 75, 40), (75, 65), (27.5, 65, 27.5, 0)]); p.cyl('cut', 75, 40, 0, 11, 16); p.cyl('cut', 0, 0, 0, 25, 16); p.write()

if __name__ == '__main__':
    for f in (lug, lug_half, corner, shaft, bridge, flange, clevis, lever, rod, plate): f()
