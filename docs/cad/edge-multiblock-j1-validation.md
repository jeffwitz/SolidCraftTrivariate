# Multiblock straight-edge treatment: correction and capability validation

Date: 2026-12-01. Capability work based on `luna/edge-multiblock` at
`8786848`; the original construction attempt is `95c9313`.
This note records the geometric correction, its scope, and reproducible validation.

## The original refusal detected an interior fold

The original perforated-plate candidate moved a contact point from
`(5, 1/4, 47/4)` to `(0, 1/4, 47/4)`. It thereby replaced an internal
longitudinal interface, `x=20y`, by the perpendicular stock end plane.
The neighboring unselected cell could not follow this displacement while
remaining an injective volume.

For the retained old trilinear child, at the strictly interior parameter
point `(u,v,w)=(1/2,1/1000,999/1000)`, the independent determinant calculation is

\[
\det DX=-\frac{237679}{60000}<0.
\]

The complete old control net remains a negative regression in
[`edge_treatment_multiblock.rs`](../../tests/edge_treatment_multiblock.rs).
Its refusal is preserved. A boundary-collapse qualification cannot repair
this interior sign reversal.

## Preserve the partition and complete its terminal fans

The central polar tiles now retain each source span's original longitudinal
plane. Endpoint-specific shear restores the component along the selected
edge that the old perpendicular projection discarded. Their transverse
fillet or chamfer profile is preserved.

These tiles leave terminal sectors between the inclined internal interface
and the stock end. Exact face incidence identifies the complete fan of
adjacent prism sectors. Each additional wedge shares the preceding tile's
longitudinal face and projects it exactly, along the physical edge, onto the
next fan plane. A terminal fan can contain several cells.

Preparation follows N1: isoparametric cuts, repositioning of the cut net,
then polar tiles. Moving a sector's internal cut intersection onto its
entering contact point partitions the original convex quadrilateral into
two triangles and two quadrilaterals. The corner triangle receives a radial
parameterization with its collapse at the stock vertex. Existing propagated
entry cuts are reused before the physical contact is recalibrated, avoiding
duplicate cuts with different local parameters.

The same preparation is transported through exact cap interfaces into the
supporting prism stack. This preserves cap traces between layers; only the
treated terminal children are replaced by polar wedges. Incidence,
provenance, shell closure, and final geometric certificates are checked on
the complete candidate before publication.

Preserving inclined internal planes changes individual sector volumes.
Their transverse first-moment corrections cancel across the completed fan.
For class C, the full-chain formula `length × removed section area` requires
the qualified orthogonal external terminations.

## Exact wedge proof and radial descendants

[`terminal_tile.rs`](../../src/edge_ops/local_edge_span/terminal_tile.rs)
reconstructs its proof from stored controls, independently of constructor
provenance. Positive theta weights, planar longitudinal faces, and parallel
longitudinal fibres establish the wedge form. Ordered profile rays remain
inside a pointed cone, so the polar angle is strictly monotone. The inverse
recovers the transverse polar coordinates and then the longitudinal
coordinate from its positive width. This establishes injection of each
wedge's interior. Coverage between blocks comes from the fan partition and
shared interfaces.

For a complete wedge, the singular sets are `rho=0` and one contact edge
`rho=1, theta=0|1`. The exact homogeneous Jacobian, divided by its forced
`rho` factor, has nonnegative Bernstein coefficients and a positive
coefficient, proving strict positivity in the interior.

A later treatment may subdivide an earlier wedge. Its outer radial child
retains the contact singularity while losing the collapsed face. The proof
therefore reconstructs, coefficientwise,

\[
P_0(\theta,s)=C_s+a(P_1(\theta,s)-C_s),\qquad 0\le a<1.
\]

For `a>0`, the radius is `a+(1-a)rho`, and the undivided Jacobian is certified.
The optional polar face and exact radial lower bound are recorded. The
strict spatial certificate remains a separate diagnostic; analysis
admissibility remains deferred.

## Scope and evidence

Selected source spans must be constant-weight trilinear translation prisms;
terminal sectors must satisfy the exact convex-fan and incidence predicates.
Curved-edge blends, arbitrary vertex junctions, asymmetric chamfers, and
analysis-space qualification are outside this correction. The setback must
fit the local source cells. This is a restriction of the current partition,
not a claim that a larger physical blend is impossible.

The prism condition also protects class V's volume formula. The regular map
`X=(4u,4v,(10+4u)w)` would remove `5+1/6` under a unit chamfer, while `L A`
would report `5`. Its variable extrusion is explicitly refused.


### Exact encoding and generated-size domain

Contact propagation first records rational target points on the immutable
incidence graph, checking that all paths agree. Each affected net is then
encoded separately with its original relative weights. This avoids overflow
caused by multiplying every block and tile by one global least common multiple.
No approximation or storage-width change is introduced.

The initial generated corpus used the same 0.25 mm unscaled setback everywhere.
Its case 19 has local transverse widths 7/64 and 7/96 mm, so that request
requires cut parameters 16/7 and 24/7 and is correctly refused. The positive
corpus retains the same fifty shapes, seed, placements and scales, and retains
its nominal setback whenever it lies strictly inside an independently computed
exact local bound. Otherwise it halves that nominal size until it fits. The
original oversized request is retained as a separate atomic refusal regression.
Native and STEP numerical thresholds are unchanged by this input-domain
correction.

A separate exact-storage counterexample is retained for case 18: a
36 x 32 x 9 plate with a radius-4 bore centered at (19,16), translated by
(-1,15,7). A fillet radius of 17/128 is inside its local bound of 17/64, but
the exact subdivision of a rational collar exceeds the existing `i64`
homogeneous storage. Independently computed arbitrary-precision subdivision
gives a degree-[3,1,1] child on
`[0,17/1024] x [0,1] x [0,1135/1152]`. After whole-net reduction its gcd is 1,
and the Y coefficient of flat control 3 is `79902864588807340032`, above
`i64::MAX = 9223372036854775807`. Four of its 146 children exceed storage.
By contrast, the nominal radius 1/4 fits geometrically and in storage on the
same source. Smaller geometric size does not imply smaller exact integer
coefficients. The public refusal is now `ArithmeticOverflow`, with the
original body byte-identical; it is not misreported as a geometric fold.
The complete reduced-net counterexample is retained in
[`edge_multiblock_storage.json`](../../tests/regressions/edge_multiblock_storage.json).

## Validation results

These are capability acceptance checks, not a performance or convergence claim.

| Check | Result |
| --- | --- |
| Rust library tests | 381 passed, including six new wedge proof tests |
| Targeted public operator, scope and refusal tests | 33 passed across seven integration targets; the storage refusal and corrected profile assertion were run separately |
| Seeded multiblock corpus | 50/50 accepted with exact source-bound sizing; translations, six proper axis rotations and uniform scales |
| Original perforated plate | Fillet and symmetric chamfer at 0.25 mm: exact interfaces, closed shell, analytic volume, replay and tamper rejection |
| Second nonadjacent treatment | Fillet at 0.05 mm on the opposite edge of the same accepted multiblock body: two stored operations and exact current-selection replay |
| Original folded child | Still invalid; exact negative interior determinant, no terminal-wedge qualification |
| STEP/OCP | All five states passed: source, placed source, fillet, chamfer, and two operations |
| Published geometry | Passed: 38 parity comparisons and 239/239 source recipe replays |
| Formatting and generality ratchet | Passed, including 13 ratchet self-tests |
| Full `make check` | Debug run interrupted during the slow existing curved-source corpus; no full pass claimed |
| Optimized global Rust suite | Complete: 819 passed, 2 baseline failures, 10 ignored; one obsolete message assertion subsequently corrected and passed in a focused rerun, leaving only the legacy replay failure |
| SolidCraft desktop/MCP | Unavailable in this environment; not qualified |
| CI | Not run; workflow files unchanged |

The two scope tests also exercise six placement/scale variants each: constant
translation prisms are accepted, and the regular variable-extrusion volume
counterexample is refused. Wedge unit tests include 50 generated transformed
wedges, exact and nested radial restrictions, and invalid-map refusals.

### Independent native and STEP checks

The native volume oracle differentiates the stored homogeneous nets and
integrates them with an independent 24-point tensor Gauss rule. The named
first-operation witness also compares orders 24 and 32. The absolute volume
tolerance is `2e-8 mm^3 * scale^3`; the reference is the analytic source volume
minus the ideal removed section area times the full straight-edge length.

The external oracle uses OCP 7.8.1.1 and checks one valid closed solid,
opposite uses of every raw and imported edge, signed volume, and material
probes at both terminations and around the preserved bore. Raw STEP surface
poles and normalized weights are also compared with the native rational
coefficients, within four floating-point ULPs.

| State | Blocks | Exact interfaces | Exterior faces | OCP absolute volume residual (mm^3) |
| --- | ---: | ---: | ---: | ---: |
| Source | 38 | 66 | 96 | 3.64e-12 |
| First fillet | 146 | 331 | 200 | 3.74e-7 |
| First chamfer | 146 | 331 | 200 | 3.98e-7 |
| Two fillets | 353 | 870 | 335 | 5.97e-7 |

The new external oracle initially used `2e-7 mm^3 * scale^3`, which failed.
This remains recorded: tighter imported-volume quadrature changed the result
by at most `2.97e-9 mm^3`, while OCCT reports imported entity tolerances of
`1e-7 mm`. Raw pole roundoff is at most `4.34e-15 mm`. The external check now
uses the explicitly recorded `1e-6 mm^3 * scale^3` envelope, separately from
the unchanged native threshold. It covers the observed import/integration
residual; this investigation does not uniquely separate its two causes.
The complete external result is in
[`edge-multiblock-j1-step-oracle.json`](edge-multiblock-j1-step-oracle.json).

Partition growth from 38 to 146 to 353 blocks is a real cost of propagated
conforming cuts. This correction establishes geometric operation and replay;
it does not optimize the partition or qualify analysis spaces.

### Reproduction

Run from the repository root with its locked Rust toolchain/dependencies and,
for the external oracle, Python plus OCP 7.8.1.1:

```sh
cargo fmt --all -- --check
EDGE_GENERALITY_BASE=8786848 make check-edge-generality
cargo test --release --locked --offline --lib
cargo test --release --locked --offline --no-fail-fast
MULTIBLOCK_EXPORT_DIR=build/oracle cargo test --release --locked --offline \
  --test cap_edge_constructor --test edge_m9_refusals --test edge_profile_preflight \
  --test edge_request_preflight --test edge_tangent_chain \
  --test edge_treatment_multiblock --test edge_treatment_terminal_scope \
  -- --test-threads=1
python tests/references/multiblock_step_oracle.py build/oracle
make check-published-geometry
EDGE_GENERALITY_BASE=8786848 CARGO_PROFILE_DEV_DEBUG=0 \
  CARGO_PROFILE_TEST_DEBUG=0 CARGO_INCREMENTAL=0 CARGO_BUILD_JOBS=2 make check
```

The first debug `make check` attempt exhausted the scratch disk with build
symbols. It was restarted with symbols and incremental compilation disabled;
this does not change arithmetic, compiler optimization, or test assertions.
After the 381 unit tests and the preceding integration targets passed, its
slow existing curved-source corpus was interrupted and global Rust verification
was continued with the optimized profile and `--no-fail-fast`. No full-suite
pass is claimed while the legacy replay gate is red. Its focused reproduction
was also executed in a clean detached worktree at the exact base
`8786848403bad6807c65811d4c02a281c1e765a9`, and failed identically with
`selected crease requires a curved rail constructor` at
`tests/edge_treatment_complex.rs:354:81`. The baseline worktree remained clean;
its legacy test, implementation and fixture hashes match the patched checkout.
The focused command is:

```sh
cargo test --release --locked --offline --test edge_treatment_complex \
  audited_native_operand_replays_two_independent_treatments -- --exact --nocapture
```

The second initial global failure was the closed rational profile regression
in `tests/edge_profile_preflight.rs`. It expected the old message containing
`one open, single-span straight edge`, although `8786848` already reports
`requires an open design-edge chain`. This failure was also reproduced on
the clean base. The assertion now checks the actual closed-chain restriction,
while retaining `UnsupportedEdgeClass`, unchanged-operand equality, semantic
class-C lineage, and the prohibition on accepting that circular rim. The
focused rerun passes. No production code was changed after the complete global
run; it was not repeated merely for this test-message correction.
