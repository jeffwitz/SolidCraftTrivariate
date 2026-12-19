Why combine offset bands and immersed THB?
===========================================

The `illustrated construction and review dossier <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/offset-thb-review.md>`_
traces the sketch operations, topology tests, fitted prototypes, equations,
controls and failures. It links the measured data, code and reproduction
instructions. This experiment is not the default analysis space.

The two subtractive spline extrusions define material intervals. The bulk
quadratic splines are restricted to this material. Additional cubic functions
follow the two turns of the lateral opening. They extend by zero value and
zero gradient into the bulk. They are added to the same displacement, not
tied to a second solid. The crossing itself, bevel and round rely on the
bulk. A manufacturable offset is a different geometric problem.

.. figure:: ../../results/offset-thb-dirichlet/ladder.png
   :alt: Errors at the two turns and in the platen reaction versus free components.

   Circles refine the transverse space. Diamonds start from level two and
   add six depth knots selected by residual work on the unaugmented field.

The transverse hierarchy alone missed the reaction threshold. Both depth
variants passed on this homogeneous part. The bands helped the sampled
stress profiles more than the global stiffness. This does not establish an
advantage at fixed computing time or a solution for a bonded material.
Compare only runs with the same physical face and displacement condition:
fixing a mean does not impose a flat platen.

The `native-domain follow-up <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/native-offset-thb.md>`_
uses the actual ruled chamfer, through and lateral profiles, and fillet
meridian to integrate the same two spaces. Guide fibres are cut at the
physical wall rather than treating their starting surface as the wall.
Both fields still pass. An independent surface flux check verifies global
moments; it does not certify local stresses on the entrance bevel.
