"""Loads, supports and grids of every case (N, mm, MPa). Run after build_histories.py."""
import json, math
from pathlib import Path
HERE = Path(__file__).parent; (HERE/'cases').mkdir(exist_ok=True)
FIX = [0, 0, 0]
def case(name, history, size, sets, steps, points=(), young=210000., poisson=.3, grid=((2, 'native_uniform'), (6, 'native_uniform'), (4, 'native_clamps'), (4, 'native_edges'), (10, 'native_edges'), (18, 'native_edges')), tet=(14, 22, 34), **more):
    """size: bounding box diagonal. grid: divisions of the diagonal and local refinement of the spline grids. tet: divisions for the tetrahedra."""
    d = dict(name=name, history=history, young=young, poisson=poisson, sets=sets, points=[list(p) for p in points],
             steps=[dict(name=n, supports=[dict(set=s, values=v) for s, v in sup], loads=[dict(set=s, **l) for s, l in loads]) for n, sup, loads in steps],
             iga=[dict(spacing=round(size/g, 4), resolve=r) for g, r in grid], tet=[round(size/t, 4) for t in tet], **more)
    (HERE/'cases'/f'{name}.json').write_text(json.dumps(d, indent=1))
BIG = ((1.5, 'native_uniform'), (4, 'native_uniform'), (8, 'native_uniform'), (14, 'native_uniform'), (2, 'native_clamps'), (6, 'native_clamps'), (12, 'native_clamps'), (3, 'native_edges'))
diag = lambda *v: math.sqrt(sum(x*x for x in v))
F = lambda *v: dict(force=list(v))
# Abaqus: 50 MPa on the lower half of the bore = (25 on all) + (25 lower, -25 upper)
case('abaqus_lug', 'abaqus_lug_half', diag(125, 25, 20), dict(WALL=['F2:side:l4'], MID=['F2:side:l3#[F2:side:l2]', 'F2:side:l3#[F2:side:l4]'], BORE=['F3:side']),
     [('SYM', [('WALL', FIX), ('MID', [None, 0, None])], [('BORE', dict(pressure=25.))]), ('ANTI', [('WALL', FIX), ('MID', [0, None, 0])], [('BORE', dict(pressure=25.))])],
     [(100, -15, 0), (100, -15, 10)] + [(round(100+15*math.cos(math.radians(a)), 9), round(-15*math.sin(math.radians(a)), 9), z) for z in (0, 10) for a in range(10, 171, 10) if a != 90], young=200000.)
# Ansys: resultant of the tapered pressure 50..500 psi on the lower half of the pin hole, spread over the whole hole
lbf = 4.4482216; res = 2*.4*.5*(50+450*2/math.pi)*lbf
case('ansys_corner_bracket', 'ansys_corner_bracket', diag(177.8, 127, 12.7), dict(PIN=['F3:side'], HOLE=['F4:side']), [('LOAD', [('PIN', FIX)], [('HOLE', F(0, -round(res, 4), 0))])], [(127, -101.6, 0)], young=206842.7, poisson=.27)
A = math.pi*(25**2-10**2)
case('calculix_stepped_shaft', 'calculix_stepped_shaft', diag(100, 100, 200), dict(BASE=['F1:bottom'], END=['F2:top']), [('LOAD', [('BASE', FIX)], [('END', dict(pressure=-100.))])], [(round(30-5*math.cos(math.radians(a)), 9), 0, round(105-5*math.sin(math.radians(a)), 9)) for a in range(5, 46, 5)])
case('hexme_bridge', 'hexme_bridge', diag(5, 10, 5), dict(FEET=['F1:-x#[F1:+y]', 'F1:-x#[F1:-y]'], DECK=['F1:+x']), [('LOAD', [('FEET', FIX)], [('DECK', dict(pressure=10.))])], [(5, 0, 0)])
case('mambo_m1_flange', 'mambo_m1_flange', diag(120, 120, 40), dict(BOLTS=['F3:side', 'F4:side', 'F5:side', 'F6:side'], BORE=['F8:side'], SEAT=['F8:bottom']),
     [('LOAD', [('BOLTS', FIX)], [('BORE', F(5000, 0, 0)), ('SEAT', F(0, 0, -5000))])], [(30, 0, 40)], grid=BIG)
case('mambo_s8_fork', 'mambo_s8_fork', diag(94, 100.5, 64), dict(TUBE=['F8:side'], CHEEK=['F2:+x'], TIP=['F3:+x']), [('LOAD', [('TUBE', FIX)], [('CHEEK', F(-2000, 0, 0)), ('TIP', F(-500, 0, 300))])], [(-32, 63, 13)], grid=BIG)
case('mambo_s22_lever', 'mambo_s22_lever', diag(96, 108, 49), dict(EYE=['F9:side'], PIN=['F10:side']), [('LOAD', [('EYE', FIX)], [('PIN', F(0, -2000, 500))])], [(0, 0, 0)], grid=BIG)
case('mambo_s9_rod', 'mambo_s9_rod', diag(330, 150, 94), dict(BIG=['F5:side'], SMALL=['F6:side']), [('LOAD', [('BIG', FIX)], [('SMALL', F(0, -10000, 2000))])], [(255, 0, 0)], grid=BIG)
case('mambo_s1_plate', 'mambo_s1_plate', diag(137.5, 102.5, 16), dict(BORE=['F4:side'], HOLE=['F3:side']), [('LOAD', [('BORE', FIX)], [('HOLE', F(0, -1000, -500))])], [(100, 40, 0)])
