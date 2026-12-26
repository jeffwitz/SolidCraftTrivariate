# Two-corner column faces

The opt-in layered builder may receive a disk whose oriented boundary
has two true corners and two regular chains. Bisect each chain in its
existing side parameter and connect those points by one straight chord.
Use opposite copies of that chord with matching endpoint weights in
aligned mode. Factor each sector into a three-sided fan. All original
boundary restrictions retain their source intervals.

This is exact on quantized data. There is no fitting allowance. Accept
only after the standard boundary, chart orientation, positive Jacobian,
coverage, interface and storage checks. Failure to certify either fan,
unresolved contacts and degenerate chains do not qualify. No change to
locked replay, default routes or analysis admissibility.

`cargo test --test two_corner_columns` checks the public regression,
50 seeded translated, rotated and scaled pockets with varying depths and
radii against analytic material and volume, and an isolated tangency.
