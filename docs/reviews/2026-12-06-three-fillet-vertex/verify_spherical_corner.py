#!/usr/bin/env python3
"""Exact SymPy oracle for a cube's three equal-radius convex edge fillets.
No code from SolidCraftTrivariate is imported. Run: python verify_spherical_corner.py
"""
import sympy as sp

s, t, lam = sp.symbols('s t lam', real=True)
r, H, L = sp.symbols('r H L', positive=True)
qs, qt = 1 + s**2, 1 + t**2
A, B, C, D = 1 - s**2, 2*s, 1 - t**2, 2*t

# Cube corner at (0,0,H), sphere centre (r,r,H-r).
x = r - r*lam*A*C/(qs*qt)
y = r - r*lam*B*C/(qs*qt)
z = H - r + r*lam*D/qt
F = sp.Matrix([x, y, z])

# Sphere on the lambda=1 side; exact volume Jacobian elsewhere.
sphere = (x-r)**2 + (y-r)**2 + (z-(H-r))**2
assert sp.cancel(sphere - r**2*lam**2) == 0
J = sp.factor(F.jacobian([lam, s, t]).det())
J_expected = 4*r**3*lam**2*(1-t**2)/(qs*qt**2)
assert sp.cancel(J-J_expected) == 0
assert J_expected.subs(lam, 0) == 0
assert J_expected.subs(t, 1) == 0
# Tangency to the three cylinders: at each shared circular seam the
# sphere gradient equals the corresponding cylinder gradient.
S_grad=sp.Matrix([2*(x-r),2*(y-r),2*(z-(H-r))])
for seam, cyl_grad in [
    ({lam:1,t:0},sp.Matrix([2*(x-r),2*(y-r),0])),
    ({lam:1,s:0},sp.Matrix([2*(x-r),0,2*(z-(H-r))])),
    ({lam:1,s:1},sp.Matrix([0,2*(y-r),2*(z-(H-r))])),
]:
    assert all(sp.cancel(v.subs(seam))==0 for v in S_grad-cyl_grad)
# Topological boundary collapses are located on reference-domain faces.
assert all(sp.cancel(v.subs(lam,0))==0 for v in (x-r,y-r,z-(H-r)))
assert sp.cancel(x.subs(t,1)-r)==0
assert sp.cancel(y.subs(t,1)-r)==0
assert sp.cancel(z.subs({t:1,lam:1})-H)==0

# Exact integrated volume of a sphere octant.
V_octant = sp.integrate(sp.integrate(sp.integrate(J, (lam,0,1)), (s,0,1)), (t,0,1))
assert sp.simplify(V_octant - sp.pi*r**3/6) == 0

# 18 tensor-product homogeneous control points for degrees (1,2,2),
# parameter order (lambda,s,t): all weights positive, integer when r,H integer.
B1 = (1-lam, lam)
B2s = ((1-s)**2, 2*s*(1-s), s**2)
B2t = ((1-t)**2, 2*t*(1-t), t**2)
qrow, arow, brow = [1,1,2], [1,1,0], [0,1,2]
crow, drow = [1,1,0], [0,1,2]
net=[]
for m in range(2):
    cell=[]
    for i in range(3):
        for j in range(3):
            W=qrow[i]*qrow[j]
            cell.append([r*(W-m*arow[i]*crow[j]),
                         r*(W-m*brow[i]*crow[j]),
                         (H-r)*W + m*r*qrow[i]*drow[j],W])
    net.append(cell)
recons=[]
for k in range(4):
    expr=sum(B1[m]*B2s[i]*B2t[j]*net[m][3*i+j][k]
             for m in range(2) for i in range(3) for j in range(3))
    recons.append(expr)
for v, target in zip(recons, [x*qs*qt,y*qs*qt,z*qs*qt,qs*qt]):
    assert sp.cancel(v-target)==0
assert all(p[3]>0 for cell in net for p in cell)

# Independent whole-body volume oracle: vertical fillet R on one vertex,
# then whole upper contour with cap fillet a (0<a<=R).
R,a = sp.symbols('R a',positive=True)
P=4*L-(2-sp.pi/2)*R
K=3+sp.pi/4
Vvert=H*R**2*(1-sp.pi/4)
Vcap=P*a**2*(1-sp.pi/4)-K*a**3*(sp.Rational(5,3)-sp.pi/2)
Vcombined=sp.expand(Vvert+Vcap)
Vcap_cham=P*a**2/sp.Integer(2)-K*a**3/sp.Integer(3)

def fmt(v):
    return f'{sp.N(v,16):.12f}'

print('Exact spherical surface and volume Jacobian: PASS')
print('Jacobian =',J)
print('18 homogeneous tensor controls (2 x 3 x 3), all weights > 0: PASS')
print('Exact octant of ball retained volume:',V_octant)
print('Exact octant of ball removed volume:',r**3-V_octant)
print('Cube 20: vertical fillet R=2, cap fillet a=1: removed',fmt(Vcombined.subs({H:20,L:20,R:2,a:1})),'mm^3')
print('Cube 20: vertical fillet R=2, cap fillet a=2: removed',fmt(Vcombined.subs({H:20,L:20,R:2,a:2})),'mm^3')
print('Cube 20: vertical fillet R=3, cap chamfer a=1: removed',fmt((Vvert+Vcap_cham).subs({H:20,L:20,R:3,a:1})),'mm^3')
print('Cube r=2, local 2x2x2 corner removed:',fmt((r**3*(1-sp.pi/6)).subs(r,2)),'mm^3')
print('All analytic checks: PASS')
