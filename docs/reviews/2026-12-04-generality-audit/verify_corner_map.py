#!/usr/bin/env python3
"""Exact sanity checks for the analytical corner-map proof in the audit.

The universal proof is the explicit inverse and determinant formula, not
the finite evaluation below. Standard library only, no float arithmetic.
"""
from fractions import Fraction as Q
from itertools import product

def add(*vectors):
    return tuple(sum(values) for values in zip(*vectors))
def scale(s, v):
    return tuple(s*x for x in v)
def determinant(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -b[0]*(a[1]*c[2]-a[2]*c[1])
            +c[0]*(a[1]*b[2]-a[2]*b[1]))
def F(u,v,w,s):
    return (max(u,0)+s*max(v,0)+s*w,
            max(-u,0)+s*max(v,0)+s*w,
            max(-v,0)+w)
def inverse(x,y,z,s):
    t=min(x,y)
    if s==1:
        return x-y,t-z,min(x,y,z)
    return x-y,-z-t,min(z,-t)

bases = [((1,0,0),(0,1,0),(0,0,1)),
         ((2,1,0),(1,3,0),(0,0,-2)),
         ((Q(3,5),Q(4,5),0),(-1,0,0),(0,0,7))]
for a,b,c in bases:
    for s in (1,-1):
        m=scale(s,add(a,b)); d=add(m,c)
        dets=[determinant(du,dv,d)
              for du,dv in product((a,scale(-1,b)),(m,scale(-1,c)))]
        assert dets == [s*determinant(a,b,c)]*4
        assert dets[0] != 0
checks=0
for s in (1,-1):
    for u,v,w in product([Q(-1),Q(-1,3),Q(0),Q(2,5),Q(1)],
                         [Q(-1),Q(-1,3),Q(0),Q(2,5),Q(1)],
                         [Q(0),Q(1,7),Q(1)]):
        assert inverse(*F(u,v,w,s),s)==(u,v,w)
        checks+=1
print('Exact checks passed: four determinants on three rational frames,')
print('and',checks,'forward/inverse examples including knot boundaries.')
print('Global proof: see the determinant and inverse identities in the audit.')
