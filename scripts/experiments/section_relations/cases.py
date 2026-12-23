"""Deterministic development inputs only. No planner calls or result filtering."""
from copy import deepcopy
from random import Random


FRAME = [(0, 0), (144, 0), (144, 96), (0, 96)]


def box(x, y, a, b):
    return [(x-a, y-b), (x+a, y-b), (x+a, y+b), (x-a, y+b)]


def recipe(cuts, height=20, stock=FRAME):
    return dict(family='sketch_layer_partition_v1', height_mm=height,
                outer=dict(id='stock', vertices=stock), construction=[],
                cuts=[dict(id=f'cut{i}', vertices=loop, z_interval_mm=[0, height])
                      for i, loop in enumerate(cuts)])


def transform(job, a, b, x, y):
    """Integer similarity with integer axial multiplier."""
    out = deepcopy(job)
    width = int((a*a + b*b)**0.5)
    assert width*width == a*a + b*b
    out['height_mm'] *= width
    for loop in [out['outer'], *out['cuts']]:
        loop['vertices'] = [(a*u-b*v+x, b*u+a*v+y) for u, v in loop['vertices']]
        if 'z_interval_mm' in loop:
            loop['z_interval_mm'][1] *= width
    return out


def generated():
    r = Random(0x5E_C710_23)
    for i in range(50):
        def move(poly, spread=4):
            return [(x+r.randint(-spread, spread), y+r.randint(-spread, spread))
                    for x, y in poly]

        h = r.randint(16, 29)
        left = [(20, 26), (58, 46), (24, 70)]
        right = [(86, 47), (123, 23), (117, 69)]
        yield 'skew', i, recipe([move(left), move(right)], h)
        yield 'cluster', i, recipe([move([(24, 20), (56, 20), (42, 43)]),
                                     move([(88, 21), (119, 18), (103, 44)]),
                                     move([(53, 78), (72, 53), (89, 77)])], h)
        yield 'row', i, recipe([box(x, 48+r.randint(-5, 5), r.randint(7, 13),
                                  r.randint(12, 19)) for x in (24, 72, 120)], h)
        yield 'grid', i, recipe([box(x+r.randint(-3, 3), y+r.randint(-3, 3),
                                   r.randint(7, 13), r.randint(6, 12))
                                  for x, y in [(38, 25), (106, 25), (106, 71), (38, 71)]], h)
        yield 'unequal', i, recipe([box(36, 48, 23, 32), move([(92, 40), (107, 48), (92, 56)], 3)], h)
        yield 'slit', i, recipe([box(51, 48, 21, 28),
                                box(93+i%3, 48+r.randint(-4, 4), 20, r.randint(23, 31))], h)
        yield 'margin', i, recipe([box(14+i%4, 48+r.randint(-7, 7), 13, 18), move(right)], h)
        u, v, s = 46+i%10, 9+i//10, 12+i%7
        tri = [(u-26, 48-v), (u, 48), (u-26, 48+v)]
        yield 'symmetry', i, recipe([tri, [(144-x, 96-y) for x, y in tri]], h+s)
        yield 'occluded', i, recipe([box(25, 48, 12, 26), box(119, 48, 12, 26),
                                  box(60+(i%25), 48+12*(i//25)+r.randint(0, 10), 6, 6)], h)
        stock = FRAME[:3]+[(86, 96), (86, 40+i%11), (58, 40+i%11), (58, 96), (0, 96)]
        yield 'notch', i, recipe([box(x, 57+r.randint(-12, 9), 13, 16) for x in (30, 114)], h, stock)
