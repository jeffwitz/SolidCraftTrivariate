//! A simple U has no point in the open left half-planes of both returns.
pub(super) const NO_KERNEL: [super::P; 8] = [
    [0, 0],
    [12, 0],
    [12, 12],
    [9, 12],
    [9, 3],
    [3, 3],
    [3, 12],
    [0, 12],
];
