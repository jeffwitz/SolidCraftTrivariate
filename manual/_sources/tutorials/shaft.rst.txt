Which solution is right? A shaft with an exact 3D field
=============================================================

The :doc:`pocket-study` compared two numerical solutions. A smaller
difference there could mean that both fields improved, or that both
made similar errors. Here you can subtract a known solution at every
sample. Try predicting which method will best resolve the last 2 mm
before looking at the error maps.

This is a **verification experiment** on a circular bar, not a way of
loading the C5 worker. The Python scripts read files emitted by specific
Rust tests. Run each group in order and allow for several full solves.
For a short exercise with a known resultant see :doc:`first-volume`.

**You will need** the repository, Rust and the Python scientific
environment described in step 3. This is a reproducible command-line
tutorial. The spatial traction is supplied by the verification driver.
The desktop's constant traction control cannot prescribe it.

1. Choose a problem with the right boundaries
---------------------------------------------

.. figure:: shaft-setup.png
   :width: 100%
   :alt: Finite circular shaft clamped below, two end tractions with identical torque and the axial decay of the added shear.

   The arrows show the direction of twist. The extra load transfers
   shear towards the centre of the end face. Its net torque is zero.
   The orange band marks the end region used for the second error norm.

A circular shaft is a useful verification specimen because its lateral
surface can stay free and its base can be clamped exactly. The usual
`shaft torsion benchmark <https://www.simscale.com/docs/validation-cases/circular-shaft-under-torque/>`_
checks twist and peak shear. Keep that torque but change the distribution
of shear on the end. Now we have an extra test of local resolution.
**Source of the analytical benchmark.** Jiann-Quo Tarn and Hsi-Hung
Chang, `Torsion of cylindrically orthotropic elastic circular bars with
radial inhomogeneity: some exact solutions and end effects
<https://doi.org/10.1016/j.ijsolstr.2007.08.012>`_, *International Journal
of Solids and Structures* **45** (2008), 303–319, study a fixed end and
prescribed end tractions in a more general material setting. Here we
derive the homogeneous isotropic case directly. The dimensions, amplitudes
and choice to excite only the first positive mode alongside uniform twist
are ours. The paper supplies the physical context, not the numerical data.

.. list-table:: Other verification problems and their limits
   :header-rows: 1
   :widths: 28 72

   * - Specimen
     - What would the comparison test?
   * - `Kirsch plate <https://doc.comsol.com/6.3/doc/com.comsol.help.models.sme.kirsch_plate/kirsch_plate.html>`_
     - Excellent hole stress test. The classical infinite plane solution
       does not give the complete field of a finite plate with free faces
       through its thickness.
   * - `Single-edge notched tension <https://www.sciencedirect.com/science/article/pii/S0308016118301650>`_
     - Useful for fracture parameters. Thickness and crack-front position
       matter. A stress intensity factor alone cannot supply a full 3D
       stress tensor throughout the specimen.
   * - `Pressurized hollow sphere <https://docs.coreform.com/cifa/2026.9/verification-manual/problems/solid_mechanics/linear_elastic_stress/pressurized-sphere/pressurized-sphere.html>`_
     - Exact radial response on doubly curved boundaries. A good next
       check for pressure, volumetric strain and curved geometry.
   * - `Manufactured elasticity solutions <https://www.sciencedirect.com/science/article/abs/pii/S0045794919301968>`_
     - Allow more general fields by deriving compatible forcing. Our
       choice satisfies homogeneous equilibrium without body forces.

2. Check the analytical field
-----------------------------

Take a solid cylinder of radius :math:`R=5` mm, length :math:`L=12` mm,
Young's modulus 70,000 MPa and Poisson ratio 0.33. Use small displacements,
:math:`G=E/[2(1+\nu)]` and cylindrical coordinates :math:`(r,\theta,z)`.
Fix all components at :math:`z=0`. On the other end apply only

.. math::

   t_\theta(r)=A\,r/R+B\,J_1(kr),\qquad
   A=1\ {\rm MPa},\quad B=2\ {\rm MPa},\quad kR=j_{2,1}\simeq5.135622302.

Here :math:`j_{2,1}` is the first positive zero of :math:`J_2`.
Why does a zero of **order two** select a displacement of **order one**?
Start with the free wall, then work back to the loaded face.

From displacement to equilibrium
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Assume homogeneous isotropic linear elasticity, no body force and a
traction-free wall at :math:`r=R`. Seek a purely circumferential field
:math:`\mathbf{u}=v(r,z)\mathbf{e}_\theta`. Differentiating the moving
basis gives :math:`\partial_\theta\mathbf{e}_\theta=-\mathbf{e}_r`.
In the orthonormal frame ordered by :math:`(r,\theta,z)` this gives

.. math::

   \nabla\mathbf{u}=
   \begin{pmatrix}0&-v/r&0\\ v_r&0&v_z\\0&0&0\end{pmatrix},
   \qquad \varepsilon=\tfrac12(\nabla\mathbf{u}+\nabla\mathbf{u}^{T}).

The trace vanishes. The volumetric term in Hooke's law drops out, so
:math:`\sigma=2G\varepsilon`. The only independent nonzero entries are

.. math::

   \tau_r=\sigma_{r\theta}=G(v_r-v/r),\qquad
   \tau_z=\sigma_{z\theta}=Gv_z.

Radial and axial equilibrium hold identically. For angular equilibrium,
the torque transmitted across a cylindrical shell is proportional to
:math:`r^2\tau_r`, with one factor of radius from area and one from
the lever arm. Balancing torque on a thin annulus gives

.. math::

   0=\frac{1}{r^2}\partial_r(r^2\tau_r)+\partial_z\tau_z
    =G\left(v_{rr}+\frac{v_r}{r}-\frac{v}{r^2}+v_{zz}\right).

Separate uniform twist from the end effect
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Set :math:`v=F(r)Z(z)`. Equating :math:`Z''/Z` to :math:`k^2` yields

.. math::

   Z''-k^2Z=0,\qquad r^2 F''+r F'+(k^2r^2-1)F=0.

For :math:`k=0`, the radial solutions are :math:`r` and :math:`1/r`.
Regularity excludes the second. The clamp leaves only a linear axial
factor proportional to :math:`z`. Enforcing :math:`Gv_z=Ar/R` gives
:math:`v_0=Arz/(GR)`. This twist creates no radial shear anywhere.

For :math:`k>0` the radial equation is
`Bessel's equation of order one <https://dlmf.nist.gov/10.2#E1>`_.
Discard :math:`Y_1` because it diverges on the axis. The clamp eliminates
the hyperbolic cosine, leaving :math:`v_1=C J_1(kr)\sinh(kz)`.
The `derivative recurrence <https://dlmf.nist.gov/10.6#E6>`_ gives

.. math::

   \frac{d}{dr}J_1(kr)-\frac{J_1(kr)}{r}=-kJ_2(kr).

Hence the free wall requires :math:`J_2(kR)=0`. Choose the first
positive root. Matching the remaining end traction requires
:math:`GCk\cosh(kL)=B`. Superposition now gives the complete solution

.. math::

   u_\theta=v=\frac{1}{G}\left[\frac{Arz}{R}
      +\frac{B}{k}J_1(kr)\frac{\sinh(kz)}{\cosh(kL)}\right].

.. math::

   \begin{aligned}
   \tau_z &= A\,r/R+B J_1(kr)\frac{\cosh(kz)}{\cosh(kL)},\\
   \tau_r &= -B J_2(kr)\frac{\sinh(kz)}{\cosh(kL)}.
   \end{aligned}

Check the boundaries and the plotted tensor
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At the base :math:`v=0`, while the reaction traction is
:math:`-\tau_z(r,0)\mathbf{e}_\theta`. At the top :math:`\tau_z=t_\theta`.
On the wall :math:`\tau_r=0`. Near the axis :math:`J_1(x)\sim x/2`
and :math:`J_2(x)\sim x^2/8`, so displacement and stress extend
continuously to zero there. These checks also establish uniqueness.
The difference of two solutions has zero boundary work, hence zero
elastic energy. Its only possible motion is rigid and the clamp removes it.

To compare with either three-dimensional solver, put :math:`c=x/r`
and :math:`s=y/r` away from the axis. Rotate both shear pairs into
Cartesian coordinates before subtracting tensors.

.. math::

   \mathbf{u}=v(-s,c,0),\qquad
   \sigma=\begin{pmatrix}
   -2cs\tau_r &(c^2-s^2)\tau_r &-s\tau_z\\
   (c^2-s^2)\tau_r &2cs\tau_r &c\tau_z\\
   -s\tau_z &c\tau_z &0
   \end{pmatrix}.

Since the stress is deviatoric, :math:`\sigma_{\rm VM}^2=
3\sigma:\sigma/2=3(\tau_r^2+\tau_z^2)`. Two stresses with opposite
signs have the same von Mises value. This is why the tables also report
the tensor difference alongside the von Mises maps. This loading cannot test the bulk modulus independently.

Recover the torque and energy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Integrate moment over concentric rings. The same derivative recurrence
gives :math:`(r^2J_2(kr))'=kr^2J_1(kr)`, so

.. math::

   I=\int_0^R r^2 J_1(kr)\,dr=\frac{R^2}{k}J_2(kR)=0,\qquad
   T=2\pi\int_0^R r^2t_\theta\,dr=\frac{\pi AR^3}{2}.

Only the top does work. Ramp the traction linearly from zero, giving
the factor one half in the strain energy. With
:math:`H=\tanh(kL)/k`, expand the product before integrating.

.. math::

   \begin{aligned}
   U&=\tfrac12\int_0^R t_\theta(r)v(r,L)\,2\pi r\,dr\\
    &=\frac{\pi}{G}\left[
      \frac{A^2LR^2}{4}+\frac{AB(L+H)}{R}I+
      B^2H\int_0^R r J_1(kr)^2\,dr\right].
   \end{aligned}

The mixed term vanishes by the torque identity. The
`Bessel product integral <https://dlmf.nist.gov/10.22#E5>`_ reduces to

.. math::

   \int_0^R r J_1(kr)^2\,dr
   =\frac{R^2}{2}\left[J_1(kR)^2-J_0(kR)J_2(kR)\right]
   =\frac{R^2}{2}J_1(kR)^2.

Substitution gives

.. math::

   U=\frac{\pi R^2}{4G}\left[A^2 L+
     \frac{2B^2}{k}J_1(kR)^2\tanh(kL)\right].

You should find **196.349541 N·mm of torque** and **0.009624028 N·mm
of strain energy**. The two contributions are 0.008953539 and
0.000670489 N·mm respectively. Set :math:`B=0` to recover classical torsion.
The extra mode adds positive energy even though it adds zero torque.

**Reproduce the check.** With SciPy from step 3, integrate the end
traction and displacement directly. This checks the factors of two
independently of the closed-form integrals above.

.. code-block:: python

   from math import pi, tanh
   from scipy.integrate import quad
   from scipy.special import j1, jn_zeros

   R, L, A, B = 5., 12., 1., 2.
   G = 70000 / (2 * (1 + 0.33))
   k = jn_zeros(2, 1)[0] / R

   def traction(r):
       return A*r/R + B*j1(k*r)

   def tip(r):
       return (A*r*L/R + B*j1(k*r)*tanh(k*L)/k) / G

   torque = 2*pi*quad(lambda r: r**2*traction(r), 0, R)[0]
   energy = pi*quad(lambda r: r*traction(r)*tip(r), 0, R)[0]
   print(f"{torque:.6f}", f"{energy:.9f}")

3. Run the same numerical methods as for the pocket
---------------------------------------------------

From the repository root, create a fresh output directory and install
the optional numerical dependencies. The Gmsh Python package needs
the system GLU library. The Python environment from the pocket tutorial
can also be reused.

.. code-block:: bash

   uv venv --python /usr/bin/python3 build/shaft-env
   py=build/shaft-env/bin/python
   uv pip install --python "$py" numpy==2.5.5 scipy==1.18.1 gmsh==4.15.2 scikit-fem==12.0.2 cvxopt==1.3.3 matplotlib
   export SHAFT_DIR=build/shaft PYTHONPATH=scripts
   export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
   mkdir -p "$SHAFT_DIR"
   cargo test --release --locked --lib shaft_fields -- --ignored --nocapture
   "$py" scripts/experiments/shaft_fem.py "$SHAFT_DIR"

Rust reads the audited cylinder from the Boolean gallery, centres it
and compresses its axial dimension from 36 to 12 mm once to make the
specimen. All six solves use the same 15 rational volumes. The test
driver integrates the azimuthal load on the top face using a power
series. The public job format remains unchanged. The polynomial Q2
spaces are the same choices as in the pocket experiment.

* **C⁰** uses independent cells joined through common trace values.
* **Selective C¹** also ties derivatives where the exact map jets permit. See :doc:`the illustrated two-patch rule <../reference/edge-continuity>`.
* **THB** adds fine functions around the loaded centre, keeping C⁰
  between original charts. A focus point is a hypothesis about where
  resolution matters. It is not an error estimator.

The three independent Gmsh meshes give P2 systems with 9,378,
20,880 and 56,874 free displacement DOFs in order of refinement. Scikit-fem assembles quadratic
tetrahedra with planar faces and evaluates the prescribed traction
using SciPy. A polygonal end face changes the applied torque slightly.
The 1 mm mesh receives 195.545 N·mm instead of 196.350 N·mm. We retain
that discrepancy rather than rescale the forces.

4. Subtract the analytical solution
------------------------------------

.. code-block:: bash

   "$py" scripts/experiments/shaft_compare.py "$SHAFT_DIR" c0-3 c0-4 c1-5 c1-7 thb-6 thb-8 fem-1.35 fem-1.0 fem-0.7
   "$py" scripts/experiments/shaft_maps.py "$SHAFT_DIR" "$SHAFT_DIR" "$SHAFT_DIR/summary.json"

Open ``shaft-fields.png`` and ``shaft-errors.png`` in the output
directory. Each grid point has the same physical position for every
method. The plane makes an angle of 0.17 radians with the x axis
and contains the shaft axis. We stop at radius 4.75 mm to stay inside
all faceted meshes. The 192 × 240 midpoint grid misses the axis itself.
All 46,080 points must be covered. Stresses come from displacement
gradients in the element containing the point, without nodal averaging.

For displacement and stress we divide the discrete norm of the
difference by that of the analytical field on the same samples.
For the tensor, both symmetric shear entries count.

.. math::

   e_\sigma(S)=
     \sqrt{\frac{\sum_{x\in S}\|\sigma_h(x)-\sigma(x)\|_F^2}
                      {\sum_{x\in S}\|\sigma(x)\|_F^2}}.

These are section errors. They do not measure a volume norm or a
boundary peak. The end subset covers :math:`10 < z < 12` mm.

.. figure:: shaft-fields.png
   :width: 100%
   :alt: Analytical von Mises and four numerical fields above signed deviations on the same longitudinal section.

   The upper row looks similar across methods. In the lower row blue
   means too low and red too high. The dashed line marks the last
   2 mm. Colours saturate at ±0.12 MPa. This first FEM mesh has
   20,880 free components. Step 5 pairs each IGA run with its own FEM.

.. figure:: shaft-errors.png
   :width: 100%
   :alt: Displacement and full tensor errors on the cut and tensor error near the end versus free displacement degrees of freedom.

   Lines connect measured runs to help locate them. Two IGA levels
   per space do not establish an asymptotic convergence rate.

Even the 56,874-DOF tetrahedral run gives a warning about using energy
as a proxy for local accuracy. Its energy bias is only +0.024%, yet
the stress tensor error is 2.76% on the cut and 4.97% near the end.

.. _shaft-matched-fields:

5. Match the free displacement budgets
--------------------------------------

Run six additional FEM solves. The search uses **only the number of free
components**, after clamping. It takes the first mesh within 1% of each
actual IGA dimension. It never uses the computed errors to pick a mesh.
This second experiment was specified after the first fixed-size runs.

.. code-block:: bash

   "$py" scripts/experiments/shaft_match.py "$SHAFT_DIR" c0-3 c1-5 thb-6 c0-4 c1-7 thb-8
   "$py" scripts/experiments/shaft_pairs.py "$SHAFT_DIR" "$SHAFT_DIR" "$SHAFT_DIR/pairs.json"

.. figure:: shaft-pairs.png
   :width: 100%
   :alt: Three columns showing signed von Mises errors for each higher-budget IGA method above its own matched FEM.

   Read vertically. Each column has a separate P2 tetrahedral solve.
   From left to right, the FEM fields have 24,342, 22,425 and 25,527
   free DOFs. All panels subtract the same analytical solution. The maps show
   the scalar invariant, while the table checks the tensor as well.

.. csv-table:: Lower budget pairs. Errors in percent, signed energy bias.
   :header: "Space","DOFs","u","Stress","End stress","Mises","Energy"
   :widths: 20 13 12 13 17 13 12

   C⁰,10422,2.563,14.377,20.724,5.647,-2.172
   FEM pair,10509,0.966,7.818,13.911,3.399,+0.063
   Selective C¹,9264,0.659,6.997,10.159,2.171,-0.559
   FEM pair,9324,1.041,7.210,12.710,3.540,+0.065
   THB,11076,0.533,5.210,6.697,1.579,-0.396
   FEM pair,11112,0.925,6.722,11.905,2.757,+0.036

.. csv-table:: Higher budget pairs. Errors in percent, signed energy bias.
   :header: "Space","DOFs","u","Stress","End stress","Mises","Energy"
   :widths: 20 13 12 13 17 13 12

   C⁰,24264,1.048,9.144,13.277,3.065,-0.910
   FEM pair,24342,0.513,4.886,8.727,2.141,+0.046
   Selective C¹,22242,0.210,3.090,4.661,0.947,-0.176
   FEM pair,22425,0.542,4.952,8.813,2.051,+0.044
   THB,25326,0.189,2.668,3.449,0.750,-0.138
   FEM pair,25527,0.481,4.272,7.524,1.687,+0.028

6. Decide what to improve
-------------------------

**C⁰ loses both pairs on this cut.** At the higher budget its tensor
error is 9.14% against 4.89% for FEM. About 96% of the squared C⁰
tensor discrepancy lies in the x–y block, including both copies of
the in-plane shear. Look at the vertical bands in the first column
and the concentration of error near the loaded end.

One approximation difference is visible without running a solver.
Classical twist alone has displacement proportional to
:math:`z(-y,x,0)`. A straight P2 tetrahedron can reproduce this physical
polynomial. On a rational circular chart the pullback involves rational
coordinates, which a polynomial Q2 field generally cannot reproduce
exactly. This identifies a limitation worth testing. It does not isolate
its contribution from cell resolution, geometry error or the added mode.

**Selective C¹ and THB give smaller field errors than their paired FEM
runs here.** Near the end, THB gives 3.45% tensor error against 7.52%
for its FEM. The selective solution gives 4.66% against 8.81%.
THB also has more unknowns than the selective run. These pairs do
not establish which of the two IGA approaches is better at equal cost.

**Do not rank these methods by absolute energy bias.** The faceted
geometry also changes the load. Energy biases can cancel, so the table
keeps the displacement, full tensor and invariant separate. For a
local stress study, first check the tensor in the region of interest.
For a compliance study, inspect the work and the load actually applied.

Compare with :doc:`pocket-study`. A smooth end mode and a sharp pocket
floor need different resolution. This shaft supplies a known answer for
the first problem. It cannot certify the peak stress in the second.
The `report with numerical records and protocols <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/shaft.md>`_
includes the actual meshes' dimensions and search history.

.. _shaft-weight-control:

7. Keep the DOFs and change only the field weights
--------------------------------------------------

Why does C⁰ lose to FEM? Remove the Bessel term by setting :math:`B=0`.
The exact solution becomes classical twist. In Cartesian components,

.. math::

   \mathbf{u}=\frac{A z}{G R}(-y,x,0).

A straight quadratic tetrahedron can represent these components,
although its faceted boundary still changes the problem. On the shaft's
circular charts, write the physical map as :math:`(X/W,Y/W,z)`.
Here :math:`X,Y,W` are tensor polynomials of degree at most two in
the cross-section parameters and :math:`z` is affine in the third.
Substituting in the exact solution gives

.. math::

   \mathbf{u}\circ\Phi
      =\frac{A}{G R}\frac{(-zY,zX,0)}{W}.

This identifies a specific missing function. A polynomial numerator
space :math:`V` can contain :math:`zX` and :math:`zY` without containing
their quotients by :math:`W`. Try the field space

.. math::

   V_W=\{v/W:\ v\in V\}.

The denominator is positive and fixed by CAD. Division is one-to-one,
so the number of independent coefficients stays the same. In the C⁰
case this is the rational quadratic space obtained by matching the
geometry weights after degree elevation and subdivision. The actual
implementation uses nodal coordinates for that space. The selective
and hierarchical runs divide their respective constrained numerator
spaces by the same denominator. No weights are fitted to the answer.

**Check the interfaces.** At the nine Q2 nodes of every shared face,
the driver checks exact agreement of the denominators. For every
promoted C¹ face it also checks their normal derivatives with the
same orientation and scale used for the field. Thus the quotient rule
preserves the constraints on these charts. Unrelated parent weight
scalings would need a separate reconciliation.

**Check the strain.** For a local nodal polynomial :math:`L_i` and
:math:`W_i=W(\xi_i)` the physical displacement at node :math:`i`
multiplies :math:`R_i=W_i L_i/W`. Differentiate the denominator too.

.. math::

   \nabla_\xi R_i=\frac{W_i}{W}
      \left(\nabla_\xi L_i-\frac{L_i}{W}\nabla_\xi W\right),
   \qquad \nabla_x R_i=J^{-T}\nabla_\xi R_i.

The load integral uses the same rational test functions. Keeping the
polynomial load vector would change the experiment.

**Reproduce the controls.** Keep the outputs of steps 3–5. Run the
following from the same shell with ``SHAFT_DIR`` still pointing to the
original runs. Use a separate directory for the new results.

.. code-block:: bash

   SHAFT_DIR=build/weight cargo test --release --locked --lib shaft_weight_controls -- --ignored --nocapture
   "$py" scripts/experiments/shaft_weights.py "$SHAFT_DIR" build/weight
   "$py" scripts/experiments/shaft_weight_maps.py "$SHAFT_DIR" build/weight build/weight build/weight/summary.json

The verification driver performs 18 new solves. For each of six spaces,
it computes classical twist twice and the combined load once with
rational weights. It reuses the original polynomial combined solve.
The same section and the same FEM comparators apply throughout. This
is a controlled research run, not a new field selector in FieldCraft.

8. Read the classical control first
----------------------------------------

.. figure:: shaft-twist.png
   :width: 100%
   :alt: Pure torsion at the higher budgets. The rational fields remove the vertical error bands visible with the polynomial fields.

   Each column keeps exactly the same free dimension. Colour measures
   signed von Mises error in MPa. The labels report relative **tensor**
   error in percent. The lower panels are almost blank because their
   errors are below the colour resolution.

At 24,264 C⁰ DOFs the classical tensor error drops from 7.50% to
:math:`6.90\times10^{-11}` **as a fraction**. All six weighted
classical runs meet the predeclared relative tolerance of
:math:`10^{-7}` for displacement, stress and energy.

You can separate interpolation from equilibrium. Give the C⁰ nodes
the exact classical displacements and differentiate the interpolated
field without solving. The polynomial interpolant still gives 7.63%
tensor error at the higher budget. The rational interpolant has
relative error below :math:`10^{-13}`. This directly exposes a field
representation limitation, even with exact nodal data.

9. Restore the end effect
-------------------------

.. figure:: shaft-weighted.png
   :width: 100%
   :alt: Signed von Mises errors from polynomial IGA, geometry-weighted IGA and matched FEM, compared with the analytical combined solution.

   The FEM row uses 24,342, 22,425 and 25,527 free DOFs from left
   to right. Keep the same colour limits as in step 5. The middle row now has
   visible error near the loaded end. The Bessel mode does not belong
   to the rational Q2 space. No smoothing is applied.

.. csv-table:: Lower budgets. Combined load, stress tensor error (%) against the analytical field.
   :header: "Space","IGA DOFs","Poly.","Rational","FEM","FEM DOFs"

   C⁰,10422,14.377,4.209,7.818,10509
   Selective C¹,9264,6.997,1.804,7.210,9324
   THB,11076,5.210,1.215,6.722,11112

.. csv-table:: Higher budgets. Combined load, stress tensor error (%) against the analytical field.
   :header: "Space","IGA DOFs","Poly.","Rational","FEM","FEM DOFs"

   C⁰,24264,9.144,2.553,4.886,24342
   Selective C¹,22242,3.090,0.845,4.952,22425
   THB,25326,2.668,0.615,4.272,25527

**What changed?** The rational fields have smaller section tensor
errors than the paired FEM in all six runs. For THB at 25,326 free
DOFs the error near the loaded end falls from 3.45% to 1.11%.
The matched FEM with 25,527 free DOFs gives 7.52% there.

What the energy deficit measures
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`a` be the elastic bilinear form, :math:`U=a(u,u)/2` and
:math:`e=u-u_h`. For a conforming Galerkin solution on the **same**
domain with the same loads, homogeneous essential data, exact integration
and an exact solve, :math:`a(e,v_h)=0` for every discrete test field.
Taking :math:`v_h=u_h` cancels the cross term. Thus

.. math::

   2U=a(e,e)+2U_h,\qquad
   \frac{\|e\|_a}{\|u\|_a}=\sqrt{1-U_h/U}.

This identity concerns the **whole volume**. It needs no stress samples.
With numerical quadrature and a finite residual the right side is a
diagnostic. Its interpretation depends on integration and solve errors.
A negative signed bias alone cannot validate those assumptions. Investigate
a positive bias instead of clipping it or taking its absolute value.

.. csv-table:: Square root of the relative energy deficit (%) from archived combined loads
   :header: "Space","Free DOFs","Polynomial","Rational"

   C⁰ 3,10422,14.74,3.65
   C⁰ 4,24264,9.54,2.34
   Selective C¹ 5,9264,7.47,1.85
   Selective C¹ 7,22242,4.19,1.01
   THB 6,11076,6.30,1.34
   THB 8,25326,3.71,0.78

For example the weighted THB 8 deficit gives 0.78%, while the sampled
section tensor error is 0.615%. These are different norms. Two levels
do not establish an asymptotic rate. The faceted FEM changes both the
domain and traction integral, so its signed bias against the cylinder
cannot be converted to this norm. A small net bias may hide cancellation.

**What remains?** Subtract the classical **stress tensors** from the
combined solutions before computing a norm. This isolates the linear
response to the additional mode. Subtracting von Mises values would
not do this. At the higher C⁰ budget, the error relative to that mode
alone falls from 10.61% to 7.74%. The classical error and the mode
error also interact, so their percentages cannot simply be added.

This supports testing geometry-weighted fields first on comparable
regular rational charts. It does not show that they will reproduce
arbitrary motions on a degree-four fillet or that they are admissible
on a singular map. See the `paired controls and error decomposition
<https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/shaft-weights.md>`_.

**Can we switch every fillet to these weights?** The
`native affine inclusion check <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/affine-admission.md>`_
found a counterexample. On a straight line in a curved cap, the physical
height varies linearly but its product with the native denominator is
cubic. The fixed-denominator quadratic field misses even unit axial strain.
An isoparametric construction would also need sufficient numerator degree.
This is a representation test, not a measured error in a loaded fillet.
