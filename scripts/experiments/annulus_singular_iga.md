# Annulus fillet contact-rail quadrature probe

Run from the repository root with Python 3 and NumPy:

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/experiments/annulus_singular_iga.py > annulus-probe.json
```

The historical diagnostic evaluates the squared H¹ seminorm of one endpoint
Q2 scalar basis function on one analytic quarter-annulus chart with a
0.25 mm fillet. It uses a smooth angular coordinate and integrates the
physical gradient against the absolute Jacobian determinant. The output
lists tensor Gauss orders 4 through 128. The highest order uses
128³ quadrature points. The script runs separately from routine tests.

Use the sequence to study quadrature near a contact rail. It does not
establish an integrability proof, a converged reference value, or the
accuracy of stresses on the full rational multipatch body.
