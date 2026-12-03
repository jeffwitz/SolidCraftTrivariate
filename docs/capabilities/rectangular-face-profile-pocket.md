# Blind spline pockets on rectangular stock

The face-profile extrusion operator takes a closed positive-weight profile
in a planar face frame, rectangular stock bounds, thickness and cut depth.
For a blind cut it constructs the walls, a floor and the material below the
floor. An exterior control point can belong to a curve lying strictly inside
the stock. The operator can establish enclosure on restricted Bernstein
spans using the stored homogeneous controls.

The existing rectangular partition is attempted first for deterministic
replay. Alternative perimeter correspondences can be proposed when the
first partition fails its Jacobian certificate. A candidate still passes
the native incidence and map checks before it can be returned. The profile
and its fit tolerance retain the face-profile input contract. These checks
qualify construction geometry only.

An independent OCCT STEP check of the tight 37 × 7.5 × 40 mm comparison
stock with a 1 mm cut yields 10956.056657015 mm³ using adaptive volume
integration. The matching tool encloses 143.943342985 mm³.

The saved side spline in the [edited-stock reproduction](../blockers/2026-12-03-spline-pocket-on-treated-side.md)
exercises a rectangular comparison solid and the stricter problem of cutting
a previously edited stock. The latter requires exact protected interfaces
with neighboring parents. The rectangular result cannot replace that stock.

Run the rectangular workflow tests with
`cargo test --release --locked --offline --test face_profile_extrusion`.
