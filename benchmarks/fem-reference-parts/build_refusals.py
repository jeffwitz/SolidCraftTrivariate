"""Small public parts that the native route refuses today, next to an equivalent drawing that it accepts."""
from part import Part
import part, pathlib, math
part.OUT = str(pathlib.Path(__file__).parent/'refused'); pathlib.Path(part.OUT).mkdir(exist_ok=True)

def rod(name, x, length, half):
    """Two eyes and a web. Only the hidden ends of the web box change between variants."""
    p = Part(name); p.cyl('', 0, 0, 0, 75, 94); p.box('join', x, -half, 37, length, 2*half, 20); p.cyl('join', 200, 0, 0, 55, 94); p.cyl('cut', 0, 0, 0, 44, 94); p.cyl('cut', 200, 0, 0, 36, 94); p.write()
def eye(name, flat):
    """Flat lever with two eyes; its straight top edge is tangent to both eyes when flat is true."""
    p = Part(name); p.box('', -60, 0, 0, 60, 108 if flat else 72, 12); p.cyl('join', -60, 90, 0, 18, 36); p.cyl('join', 0, 90, 0, 18, 36)
    if not flat: p.box('join', -60, 72, 0, 60, 12, 36)
    p.cyl('cut', -60, 90, 0, 9, 36); p.cyl('cut', 0, 90, 0, 9, 36); p.write()
def tube_on_plate(name):
    """MAMBO S1 reduced to a box and a tube: the plate edge y = -8 crosses the tube wall."""
    p = Part(name); p.box('', -40, -8, 0, 140, 73, 16); p.cyl('join', 0, 0, 0, 37.5, 63); p.cyl('cut', 0, 0, 0, 25, 63); p.cyl('cut', 75, 40, 0, 11, 16); p.write()
def flange8(name):
    """MAMBO M1 with its eight holes: the four at 45 degrees need a rounded centre."""
    p = Part(name); p.cyl('', 0, 0, 0, 60, 20); p.cyl('join', 0, 0, 20, 30, 20)
    for i in range(8): p.cyl('cut', round(50*math.cos(i*math.pi/4), 6)+0., round(50*math.sin(i*math.pi/4), 6)+0., 0, 5, 20)
    p.cyl('cut', 0, 0, 0, 12.5, 20); p.cyl('cut', 0, 0, 20, 17.5, 20); p.write()
def rod3(name):
    """MAMBO S9 with its three eyes, webs slightly narrower than the tangents."""
    p = Part(name); p.cyl('', 0, 0, 0, 75, 94); p.poly('join', 37, 20, [(0, -60), (200, -45), (200, 45), (0, 60)]); p.cyl('join', 200, 0, 0, 55, 94)
    dx, dy = 142.76, -82.68; l = math.hypot(dx, dy); n = (-dy/l, dx/l); r = lambda v: round(v, 3)
    p.poly('join', 37, 20, [(r(200-45*n[0]), r(-45*n[1])), (r(342.76-30*n[0]), r(dy-30*n[1])), (r(342.76+30*n[0]), r(dy+30*n[1])), (r(200+45*n[0]), r(45*n[1]))])
    p.cyl('join', 342.76, dy, 0, 37, 94); p.cyl('cut', 0, 0, 0, 44, 94); p.cyl('cut', 200, 0, 0, 36, 94); p.cyl('cut', 342.76, dy, 0, 18, 94); p.write()
if __name__ == '__main__':
    rod('rod_web_from_0', 0, 200, 50); rod('rod_web_from_minus_10', -10, 220, 50); eye('lever_tangent_top', True); eye('lever_open_top', False)
    tube_on_plate('tube_on_plate'); flange8('flange_eight_holes'); rod3('rod_three_eyes')
