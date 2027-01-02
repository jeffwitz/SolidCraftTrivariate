//! Source curves of a sketch loop, with every test reduced to integer signs.
//!
//! Each test compares a form at a homogeneous control `[x, y, w]`, `w > 0`,
//! with the tolerance of the curve. Form and tolerance share one positive
//! integer scale.

use crate::exact::{
    bezier::Q,
    planar::{dot, sub, Point},
    projective::integer_controls,
};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::cmp::Ordering;

pub(crate) type Control = [BigInt; 3];

/// A linear form `a x + b y + c w` and its tolerance, both times one length.
#[derive(Clone, Debug)]
pub(crate) struct Offset([BigInt; 4]);

impl Offset {
    fn new(direction: &Point, origin: &Point, tolerance: &Q) -> Self {
        let constant = -dot(direction, origin);
        let [a, b] = direction.clone();
        Self(integer_controls(&[[a, b, constant, tolerance.clone()]]).swap_remove(0))
    }

    /// Compare with the tolerance times `side`, which is 1, 0 or -1.
    pub(crate) fn compare(&self, p: &Control, side: i32) -> Ordering {
        let [a, b, c, tolerance] = &self.0;
        (a * &p[0] + b * &p[1] + (c - tolerance * side) * &p[2])
            .sign()
            .cmp(&num_bigint::Sign::NoSign)
    }
}

/// `s (x² + y²) + a x w + b y w + c w²`, the squared distance to a centre
/// minus the squared radius, and its two one-sided tolerances.
#[derive(Clone, Debug)]
pub(crate) struct Circle([BigInt; 6]);

impl Circle {
    /// Compare at `[x² + y², x w, y w, w²]` with the circle, or with the
    /// circle moved by the tolerance outward (1) or inward (-1).
    pub(crate) fn compare(&self, squares: &[BigInt; 4], side: i32) -> Ordering {
        let [s, a, b, c, inside, outside] = &self.0;
        let constant = match side {
            0 => c.clone(),
            1 => c - outside,
            _ => c + inside,
        };
        (s * &squares[0] + a * &squares[1] + b * &squares[2] + constant * &squares[3])
            .sign()
            .cmp(&num_bigint::Sign::NoSign)
    }

    pub(crate) fn centre(&self) -> Point {
        let half: BigInt = &self.0[0] * -2;
        [1, 2].map(|i| Q::new(self.0[i].clone(), half.clone()))
    }
}

#[derive(Clone, Debug)]
pub(crate) enum Support {
    Line(Offset),
    Circle(Circle),
}

/// A line, or an arc of at most a quarter turn.
#[derive(Clone, Debug)]
pub(crate) struct Curve {
    /// Quadratic controls with one common scale, in the order of the loop.
    pub(crate) net: [Control; 3],
    /// Squared length of a line, squared radius of an arc.
    pub(crate) size2: Q,
    /// Signed advance from the start and past the end, counterclockwise.
    pub(crate) start: Offset,
    pub(crate) end: Offset,
    /// The previous and the next curve counterclockwise are pieces of the
    /// same drawn arc.
    pub(crate) continued: [bool; 2],
    pub(crate) support: Support,
}

pub(crate) fn point(c: &Control) -> Point {
    [0, 1].map(|i| Q::new(c[i].clone(), c[2].clone()))
}

/// Controls of a curve from points and weights, with one common scale.
pub(crate) fn net(points: [(&Point, Q); 3]) -> [Control; 3] {
    let controls = points.map(|(p, w)| [&p[0] * &w, &p[1] * &w, w]);
    integer_controls(&controls)
        .try_into()
        .expect("three controls")
}

pub(crate) fn segment(a: &Point, b: &Point) -> [Control; 3] {
    let half = Q::new(1.into(), 2.into());
    let middle = [0, 1].map(|i| (&a[i] + &b[i]) * &half);
    net([(a, Q::one()), (&middle, Q::one()), (b, Q::one())])
}

fn normal(v: &Point) -> Point {
    [-v[1].clone(), v[0].clone()]
}

impl Curve {
    pub(crate) fn line(a: &Point, b: &Point, relative: &Q) -> Option<Self> {
        let u = sub(b, a);
        let size2 = dot(&u, &u);
        if size2.is_zero() {
            return None;
        }
        // Offsets are multiplied by the length, hence the squared length.
        let tolerance = relative * &size2;
        Some(Self {
            net: segment(a, b),
            start: Offset::new(&u, a, &tolerance),
            end: Offset::new(&u, b, &tolerance),
            continued: [false; 2],
            support: Support::Line(Offset::new(&normal(&u), a, &tolerance)),
            size2,
        })
    }

    /// Counterclockwise from `a` to `b`. `b` may miss the circle through `a`;
    /// the caller bounds that amount.
    pub(crate) fn arc(a: &Point, b: &Point, centre: &Point, relative: &Q) -> Option<Self> {
        let (p, q) = (sub(a, centre), sub(b, centre));
        let size2 = dot(&p, &p);
        if size2.is_zero() {
            return None;
        }
        let cosine = dot(&p, &q) / &size2;
        if cosine < -Q::new(1.into(), 4.into()) {
            return None;
        }
        let k = (Q::one() + cosine).recip();
        let apex = [0, 1].map(|i| &centre[i] + (&p[i] + &q[i]) * &k);
        let tolerance = relative * &size2;
        let twice = &tolerance + &tolerance;
        let square = relative * &tolerance;
        let minus_two = -(Q::one() + Q::one());
        // |x - c| >= r (1 - e) is |x - c|² - r² >= -(2 e - e²) r².
        let circle = integer_controls(&[[
            Q::one(),
            &minus_two * &centre[0],
            &minus_two * &centre[1],
            dot(centre, centre) - &size2,
            &twice - &square,
            twice + square,
        ]]);
        Some(Self {
            net: net([(a, Q::one()), (&apex, Q::one()), (b, &k + &k)]),
            start: Offset::new(&normal(&p), a, &tolerance),
            end: Offset::new(&normal(&q), b, &tolerance),
            continued: [false; 2],
            support: Support::Circle(Circle(circle.into_iter().next()?)),
            size2,
        })
    }

    /// The point is farther than the tolerance from the whole line or circle.
    pub(crate) fn off_support(&self, x: &Control) -> bool {
        match &self.support {
            Support::Line(line) => line.compare(x, -1).is_lt() || line.compare(x, 1).is_gt(),
            Support::Circle(circle) => {
                let squares = [
                    &x[0] * &x[0] + &x[1] * &x[1],
                    &x[0] * &x[2],
                    &x[1] * &x[2],
                    &x[2] * &x[2],
                ];
                circle.compare(&squares, -1).is_lt() || circle.compare(&squares, 1).is_gt()
            }
        }
    }

    /// The point is farther than the tolerance from this curve.
    fn beyond(&self, x: &Control) -> bool {
        self.off_support(x) || self.start.compare(x, -1).is_lt() || self.end.compare(x, 1).is_gt()
    }
}

/// Membership in a simple loop, or nothing within the tolerance of a curve.
pub(crate) fn membership(curves: &[Curve], x: &Control) -> Option<bool> {
    curves
        .iter()
        .all(|c| c.beyond(x))
        .then(|| within(curves.iter().map(|c| &c.net), x))
}

fn determinant(a: &Control, b: &Control, c: &Control) -> BigInt {
    crate::exact::vector::determinant3([a, b, c])
}

/// Inside a closed outline of quadratic spans, by parity. The chords form a
/// polygon; each span then adds or removes the region between its chord and
/// its conic. That region is `b² < 4 a c` in signed areas, so no root is taken.
pub(crate) fn within<'a>(spans: impl Iterator<Item = &'a [Control; 3]>, x: &Control) -> bool {
    let above = |p: &Control| &p[1] * &x[2] > &x[1] * &p[2];
    spans.fold(false, |inside, [a, m, b]| {
        let (up_a, up_b) = (above(a), above(b));
        let turn = determinant(a, b, x);
        let crossed = up_a != up_b && !turn.is_zero() && turn.is_positive() == up_b;
        let whole = determinant(a, m, b);
        let parts = [
            determinant(x, m, b),
            determinant(a, x, b),
            determinant(a, m, x),
        ];
        let between = !whole.is_zero()
            && parts
                .iter()
                .all(|v| !v.is_zero() && v.is_positive() == whole.is_positive())
            && &parts[1] * &parts[1] < &parts[0] * &parts[2] * 4;
        inside ^ crossed ^ between
    })
}
