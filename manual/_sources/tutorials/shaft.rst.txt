Which solution is right? A shaft with an exact 3D field
=============================================================

The :doc:`pocket-study` compared two numerical solutions. A smaller
difference there could mean that both fields improved, or that both
made similar errors. Here you can subtract a known solution at every
sample. Try predicting which method will best resolve the last 2 mm
before looking at the error maps.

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
The `literature on torsion end effects <https://www.sciencedirect.com/science/article/pii/S002076830700306X>`_
examines why prescribing tractions point by point matters. The isotropic
example below uses our own choice of a single separated mode.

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

Here :math:`j_{2,1}` is the first positive zero of the Bessel function
:math:`J_2`. In this example only the circumferential displacement is nonzero.

.. math::

   u_\theta=\frac{1}{G}\left[\frac{A rz}{R}
      +\frac{B}{k}J_1(kr)\frac{\sinh(kz)}{\cosh(kL)}\right].

The field is divergence-free. In the absence of body forces the remaining
equilibrium equation is
:math:`u_{\theta,rr}+u_{\theta,r}/r-u_\theta/r^2+u_{\theta,zz}=0`.
The Bessel equation cancels the radial and axial terms. Both terms vanish
at the clamp and vary linearly with radius near the axis. The
`Bessel derivative identities <https://dlmf.nist.gov/10.6>`_ give the
two nonzero shear components and their symmetric counterparts.

.. math::

   \sigma_{z\theta}=G\,\partial_z u_\theta
     =A\,r/R+B J_1(kr)\frac{\cosh(kz)}{\cosh(kL)},\qquad
   \sigma_{r\theta}=G(\partial_r u_\theta-u_\theta/r)
     =-B J_2(kr)\frac{\sinh(kz)}{\cosh(kL)}.

The latter vanishes on the free cylindrical wall. The former gives
the prescribed end load. Compute von Mises as
:math:`\sqrt{3(\sigma_{z\theta}^2+\sigma_{r\theta}^2)}`. The loading is
axisymmetric, but both solvers use three displacement components on the
full cylinder. This test cannot check the bulk modulus independently.

**Check two numbers before reading the maps.** Integrating
:math:`r^2 J_1(kr)` gives :math:`R^2 J_2(kR)/k=0`. This removes the
extra torque and the cross term in the end work. The integral of
:math:`r J_1(kr)^2` is :math:`R^2 J_1(kR)^2/2` over the radius. Thus

.. math::

   T=\frac{\pi A R^3}{2},\qquad
   U=\frac{\pi R^2}{4G}\left[A^2 L+
     \frac{B^2}{k}J_1(kR)^2\tanh(kL)\right].

You should find **196.349541 N·mm of torque** and **0.009624028 N·mm
of strain energy**. Equal torque does not imply equal energy.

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
* **Selective C¹** also ties derivatives where the exact map jets permit.
* **THB** adds fine functions around the loaded centre, keeping C⁰
  between original charts. A focus point is a hypothesis about where
  resolution matters. It is not an error estimator.

Gmsh creates three independent meshes. Scikit-fem assembles quadratic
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
   All panels subtract the same analytical solution. The maps show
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

**FEM has the smaller absolute energy bias in every pair.** Its faceted
geometry also changes the load. Energy biases can cancel, so the table
keeps the displacement, full tensor and invariant separate. For a
local stress study, first check the tensor in the region of interest.
For a compliance study, inspect the work and the load actually applied.

Compare with :doc:`pocket-study`. A smooth end mode and a sharp pocket
floor need different resolution. This shaft supplies a known answer for
the first problem. It cannot certify the peak stress in the second.
The `report with numerical records and protocols <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/shaft.md>`_
includes the actual meshes' dimensions and search history.
