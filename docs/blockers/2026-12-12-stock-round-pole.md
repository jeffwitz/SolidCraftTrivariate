# Stock round pole and native polynomial analysis

The desktop study on revision 0da7af695d4d (three exterior fillets,
0.25 mm) failed before assembly, with certified polynomial Q2, h0,
automatic integration, order 16, fixed start and end traction (0,0,-1).
The error was "unproved simple-rail or regular native Jacobian".

The two spherical spans map their full outer upper rail to
(31/4, 1/4, 21/4) mm. In normalized span coordinates use distances
v and t inward from those two faces. Expanding det(H,Hu,Hv,Ht)
up to sign with the saved homogeneous controls gives zero constant
and first derivatives along the rail. At longitudinal parameter 1/2
both maps have rank two and a nonzero quadratic term. Thus the
current positive linear lower bound is impossible. The u derivative
vanishes while the other two tangent vectors are independent there.
For a free Q2 function varying along the collapsed rail the cofactor
times its gradient need not vanish. Its squared physical gradient
integral can diverge logarithmically, since the determinant is at most
O((v+t)^2) locally. Finite interior quadrature cannot certify this space.

Next candidate: identify all displacement coefficients along each
collapsed trace and across the shared pole, including adjacent cells.
Prove a quadratic lower bound and first-order cofactor-gradient
cancellation for the constrained basis, then integrate constrained
functions before assembling stiffness. Verify load transfer and field
evaluation separately. This changes analysis admission and the field
space. Keep the existing refusal until that extension is qualified.

Update: [constrained Q2 reception](../reviews/stock-round-pole/README.md) resolves the exterior study. The original unconstrained space remains inadmissible.
