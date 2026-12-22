//! Orientation of three linearly moving vertices, over the *whole* interval.
//! With s=t/(1-t), the sign is that of a + b*s + c*s² on [0,+inf).
use super::{
    bezier::Q,
    planar::{cross2, lerp, sub, Point},
};
use num_traits::Signed;

pub(crate) fn left(start: [&Point; 3], end: [&Point; 3]) -> bool {
    let pair = |[p, q, r]: [&Point; 3]| (sub(q, p), sub(r, p));
    let ((u, v), (x, y)) = (pair(start), pair(end));
    let (a, c) = (cross2(&u, &v), cross2(&x, &y));
    if !(a.is_positive() && c.is_positive()) {
        return false;
    }
    let b = cross2(&u, &y) + cross2(&x, &v);
    !b.is_negative() || b.pow(2) < (&a + &a) * (&c + &c)
}

/// The point cannot touch a moving nonincident edge if they stay on
/// opposite sides of one coordinate plane through the point or if the
/// orientation is strict.
pub(crate) fn clear(start: [&Point; 3], end: [&Point; 3], depth: usize) -> bool {
    let separated = |p: [&Point; 3], d: usize, less: bool| {
        let [a, b, c] = p;
        if less {
            a[d] < c[d] && b[d] < c[d]
        } else {
            a[d] > c[d] && b[d] > c[d]
        }
    };
    if (0..2).any(|d| {
        [true, false]
            .into_iter()
            .any(|less| separated(start, d, less) && separated(end, d, less))
    }) || left(start, end)
        || left([start[1], start[0], start[2]], [end[1], end[0], end[2]])
    {
        return true;
    }
    if depth == 0 {
        return false;
    }
    let half = Q::new(1.into(), 2.into());
    let mid: [Point; 3] = std::array::from_fn(|i| lerp(start[i], end[i], &half));
    let m = mid.each_ref();
    clear(start, m, depth - 1) && clear(m, end, depth - 1)
}
