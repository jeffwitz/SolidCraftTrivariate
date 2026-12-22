//! Enclose the opening with an inset, convex rim. Add every first-hit
//! switch before pairing the angular stations on the rim and the hole.
use super::{q, Point, Sweep, Q};
use crate::exact::planar::lerp;
use num_traits::{Signed, Zero};

fn rectangle(s: &Sweep<'_>, scale: &Q, centered: bool) -> [Point; 4] {
    let [x, y]: [[Q; 2]; 2] = std::array::from_fn(|i| {
        let [lo, hi] = &s.bounds[i];
        let mut a = q(0);
        let mut b = s.req.size[i].clone();
        let c = &s.map.vertex[i];
        // If the opposite plane and side i never compete in the hull,
        // reserve that clearance before distributing the remaining room.
        if s.active.0[i] != s.active.0[2] {
            if c < lo {
                a = a.max(c.clone());
            }
            if c > hi {
                b = b.min(c.clone());
            }
        }
        let (lo, hi) = if centered {
            (&s.center[i], &s.center[i])
        } else {
            (lo, hi)
        };
        [lo + (a - lo) * scale, hi + (b - hi) * scale]
    });
    [
        [x[0].clone(), y[0].clone()],
        [x[1].clone(), y[0].clone()],
        [x[1].clone(), y[1].clone()],
        [x[0].clone(), y[1].clone()],
    ]
}

pub(super) fn candidates(s: &Sweep<'_>) -> Vec<Vec<Point>> {
    let mut result = vec![];
    // Try both a homothety of the safe rectangle and a distribution
    // of the control-hull margins. Moving the bevel ends changes the
    // angular cuts through the far stock without changing the bore.
    for (centered, scale) in [
        (true, q(3) / q(4)),
        (false, q(1) / q(2)),
        (false, q(2) / q(3)),
        (false, q(1) / q(3)),
        (false, q(1) / q(4)),
        (false, q(3) / q(4)),
    ] {
        let rect = rectangle(s, &scale, centered);
        for trim in [q(1) / q(4), q(1) / q(3), q(3) / q(8), q(1) / q(8), q(0)] {
            let mut raw = vec![];
            for i in 0..4 {
                let (a, b) = (&rect[i], &rect[(i + 1) % 4]);
                raw.push(lerp(a, b, &trim));
                if !trim.is_zero() {
                    raw.push(lerp(b, a, &trim));
                }
            }
            let mut rim = vec![];
            for (p, r) in raw.iter().zip(raw.iter().cycle().skip(1)) {
                rim.push(p.clone());
                if let Some([i, j]) = s.active.pair() {
                    let gap = |p| {
                        let t = s.map.depth(p);
                        &t[i] - &t[j]
                    };
                    let a = gap(p);
                    let b = gap(r);
                    if (&a * &b).is_negative() {
                        rim.push(lerp(p, r, &(&a / (&a - b))));
                    }
                }
            }
            if rim.iter().all(|p| {
                let t = s.map.depth(p);
                let first = t.iter().min().unwrap();
                (0..3).all(|i| s.active.0[i] || &t[i] > first)
            }) {
                result.push(rim);
            }
        }
    }
    result
}
