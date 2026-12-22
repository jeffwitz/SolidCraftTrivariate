# Capability: whole-net integer storage

For the storage step of a homogeneous net with three or four components,
reduce **one common scale**, not each point separately. The input is a
finite nonempty net of signed `i128` controls. The constructor checks size,
positive weights and the admitted domain; a point key is not a net. Take
one unsigned GCD of all absolute values, divide exactly, and check conversion
to `i64` component by component. A positive weight excludes a divisor of
2^127. No approximation or change of relative weights, orientation, map
class, analysis status or tolerance. A zero net or an out-of-range primitive
component fails before publication, with the caller's own diagnostic.

`exact::homogeneous_i64` serves guarded sketch bores, counterbores,
countersinks, interval bores, rational sectors, framed and enclosing face
profiles, quadratic triangle restrictions and the storage step of the old
oblique pocket experiment. The latter's admission problem is separate.
Unreduced fixed-gauge formats do **not** go through this adapter. Constructors
still own their refusal and audit contracts. No engine switch or retirement.

`cargo test --profile iter --lib exact::tests` includes 50 seeded nets
with coprime weights, signed coordinates, common scales exceeding `i64`,
permuted, scaled and translated copies, and separate zero, weight, position
and signed-limit controls. Exercise the family integration tests as well.
