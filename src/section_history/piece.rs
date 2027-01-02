//! Pieces of a block or of a curve, and their relation to a source curve.

use crate::{
    exact::{
        bezier::{integer_tensor_value, Q},
        planar::{cross2, dot, sub, Point},
        tensor_jacobian::weighted_product,
        tensor_subdivision::halve_controls,
    },
    plane_history::curve::{point, Control, Curve, Support},
};
use num_bigint::BigInt;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cell::OnceCell;

const NET: &str = "the net has the size of its degrees";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Relation {
    /// The piece is on one side of the curve, except for points within the
    /// tolerance of the curve.
    Clear,
    /// A curve piece that stays within the tolerance of this curve.
    Along,
    Unknown,
}

/// Integer homogeneous controls of a biquadratic patch or of a quadratic
/// curve. All controls share one scale; a common positive factor is free.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub(super) net: Vec<Control>,
    degrees: [usize; 3],
    squares: OnceCell<Vec<[BigInt; 4]>>,
    rough: OnceCell<f64>,
}

impl Piece {
    fn new(net: Vec<Control>, degrees: [usize; 3]) -> Self {
        Self {
            net,
            degrees,
            squares: OnceCell::new(),
            rough: OnceCell::new(),
        }
    }

    pub(super) fn patch(net: Vec<Control>) -> Self {
        Self::new(net, [2, 2, 0])
    }

    pub(super) fn curve(net: &[Control; 3]) -> Self {
        Self::new(net.to_vec(), [2, 0, 0])
    }

    /// Bernstein coefficients of `x² + y²`, `x w`, `y w` and `w²`, each times
    /// the same positive binomial for the four functions.
    fn squares(&self) -> &[[BigInt; 4]] {
        self.squares.get_or_init(|| {
            let [x, y, w] =
                [0, 1, 2].map(|i| self.net.iter().map(|p| p[i].clone()).collect::<Vec<_>>());
            let product = |a, b| weighted_product(self.degrees, a, b).expect(NET);
            let (xx, yy, xw) = (product(&x, &x), product(&y, &y), product(&x, &w));
            let (yw, ww) = (product(&y, &w), product(&w, &w));
            let mut rest = xw.into_iter().zip(yw).zip(ww);
            xx.into_iter()
                .zip(yy)
                .map(|(a, b)| {
                    let ((c, d), e) = rest.next().expect(NET);
                    [a + b, c, d, e]
                })
                .collect()
        })
    }

    pub(super) fn halves(&self) -> Vec<Piece> {
        let mut nets = vec![self.net.clone()];
        for axis in (0..3).filter(|&a| self.degrees[a] > 0) {
            nets = nets
                .iter()
                .flat_map(|n| halve_controls(self.degrees, n, axis).expect(NET))
                .collect();
        }
        nets.into_iter()
            .map(|n| Self::new(n, self.degrees))
            .collect()
    }

    /// Point at `(u / 8, v / 8)`.
    pub(super) fn value(&self, u: u32, v: u32) -> Control {
        integer_tensor_value(self.degrees, &self.net, [u, v, 0], 8)
    }

    pub(super) fn ends(&self) -> [Point; 2] {
        [point(&self.net[0]), point(&self.net[self.net.len() - 1])]
    }

    /// Squared diagonal of the box of the control polygon.
    fn extent2(&self) -> Q {
        let points: Vec<Point> = self.net.iter().map(point).collect();
        [0, 1]
            .map(|i| {
                let v = || points.iter().map(|p| &p[i]);
                let d = v().max().expect(NET) - v().min().expect(NET);
                &d * &d
            })
            .into_iter()
            .sum()
    }

    /// Rough diagonal, to choose what to cut. Never used in a proof.
    pub(super) fn rough_extent(&self) -> f64 {
        *self.rough.get_or_init(|| {
            let points: Vec<_> = self.net.iter().map(rough_point).collect();
            let side = |i: usize| {
                let v = points.iter().map(|p| p[i]);
                v.clone().fold(f64::MIN, f64::max) - v.fold(f64::MAX, f64::min)
            };
            side(0).hypot(side(1))
        })
    }

    /// For messages only.
    pub(super) fn place(&self) -> [f64; 2] {
        rough_point(&self.value(4, 4))
    }

    /// The box is not larger than `relative` times the root of `size2`.
    pub(super) fn within_size(&self, size2: &Q, relative: &Q) -> bool {
        // The rough test only avoids exact work: `false` cuts again.
        let rough = size2.to_f64().unwrap_or(f64::INFINITY).sqrt()
            * relative.to_f64().unwrap_or(f64::INFINITY);
        self.rough_extent() <= 2.0 * rough && self.extent2() <= relative * relative * size2
    }

    /// The control polygons are farther apart than the root of `slack2`. Tries
    /// the axes and the normals of the control legs and chords.
    pub(super) fn apart(&self, other: &Self, slack2: &Q) -> bool {
        let axes = [
            [BigInt::one(), BigInt::zero()],
            [BigInt::zero(), BigInt::one()],
        ];
        let normals = [self, other].into_iter().flat_map(|r| {
            [(0, 2), (0, 1), (1, 2)].map(|(a, b)| {
                let (a, b) = (&r.net[a], &r.net[b]);
                [&a[1] * &b[2] - &b[1] * &a[2], &b[0] * &a[2] - &a[0] * &b[2]]
            })
        });
        axes.into_iter().chain(normals).any(|n| {
            let along = |r: &Self| -> Vec<BigInt> {
                r.net
                    .iter()
                    .map(|p| &n[0] * &p[0] + &n[1] * &p[1])
                    .collect()
            };
            let (p, q) = (along(self), along(other));
            let least = (&n[0] * &n[0] + &n[1] * &n[1]) * slack2.numer();
            let gap = |v: &BigInt, a: &Control, u: &BigInt, b: &Control| u * &a[2] - v * &b[2];
            let positive = gap(&p[0], &self.net[0], &q[0], &other.net[0]).is_positive();
            p.iter().zip(&self.net).all(|(v, a)| {
                q.iter().zip(&other.net).all(|(u, b)| {
                    // u / b.w - v / a.w, times both weights.
                    let d = gap(v, a, u, b);
                    let w = &a[2] * &b[2];
                    !d.is_zero()
                        && d.is_positive() == positive
                        && &d * &d * slack2.denom() > &least * &w * &w
                })
            })
        })
    }

    /// On one closed side of the support of `curve`: above, then below, each
    /// allowed to pass it by the tolerance times `slack`.
    fn one_side(&self, curve: &Curve, slack: i32) -> [bool; 2] {
        match &curve.support {
            Support::Line(l) => [
                self.net.iter().all(|p| l.compare(p, -slack).is_ge()),
                self.net.iter().all(|p| l.compare(p, slack).is_le()),
            ],
            Support::Circle(c) => [
                self.squares().iter().all(|s| c.compare(s, -slack).is_ge()),
                self.squares().iter().all(|s| c.compare(s, slack).is_le()),
            ],
        }
    }

    /// Before the start or past the end of `curve`. A piece that only lies on
    /// the normal at an end does not count: it may cross from one curve to the
    /// next exactly there.
    fn outside_ends(&self, curve: &Curve) -> bool {
        let start = || self.net.iter().map(|p| curve.start.compare(p, 0));
        let end = || self.net.iter().map(|p| curve.end.compare(p, 0));
        start().all(|o| o.is_le()) && start().any(|o| o.is_lt())
            || end().all(|o| o.is_ge()) && end().any(|o| o.is_gt())
    }

    /// Between the normals at both ends of `curve`, within the tolerance. An
    /// end where the same drawn arc goes on does not limit the piece.
    fn between_ends(&self, curve: &Curve) -> bool {
        let [before, after] = curve.continued;
        (before || self.net.iter().all(|p| curve.start.compare(p, -1).is_ge()))
            && (after || self.net.iter().all(|p| curve.end.compare(p, 1).is_le()))
    }

    /// Within the tolerance of the whole line or circle of `curve`.
    pub(super) fn follows_support(&self, curve: &Curve) -> bool {
        self.one_side(curve, 1) == [true; 2]
    }

    /// Every point of the piece is within the tolerance of `curve` itself.
    pub(super) fn is_within_tolerance(&self, curve: &Curve) -> bool {
        self.net
            .iter()
            .all(|p| curve.start.compare(p, -1).is_ge() && curve.end.compare(p, 1).is_le())
            && self.follows_support(curve)
    }

    /// In the small tolerance zone just past an end of `curve`.
    pub(super) fn is_at_end(&self, curve: &Curve) -> bool {
        self.outside_ends(curve) && self.is_within_tolerance(curve)
    }

    /// The curve does not cross the piece. No tolerance.
    pub(super) fn avoids(&self, curve: &Curve) -> bool {
        let [above, below] = self.one_side(curve, 0);
        self.outside_ends(curve) || above != below
    }

    /// The tolerance has one condition: it may cross the curve only between
    /// its ends. Past an end, a thin piece could otherwise cross two tangent
    /// curves at their joint and be taken whole for one side.
    pub(super) fn relation(&self, curve: &Curve) -> Relation {
        if self.outside_ends(curve) {
            return Relation::Clear;
        }
        let along = self.degrees[1] == 0;
        match self.one_side(curve, 1) {
            [false, false] => Relation::Unknown,
            [true, true] if along && self.between_ends(curve) => Relation::Along,
            [true, true] if along => Relation::Unknown,
            _ if self.between_ends(curve) || self.avoids(curve) => Relation::Clear,
            _ => Relation::Unknown,
        }
    }
}

fn rough_point(p: &Control) -> [f64; 2] {
    // Drop common low bits first: a net can exceed the floating range.
    let shift = p[2].bits().saturating_sub(64);
    let [x, y, w] = [0, 1, 2].map(|i| (&p[i] >> shift).to_f64().unwrap_or(f64::NAN));
    [x / w, y / w]
}

/// A side and a piece both follow `curve`. The side extends past both ends of
/// the piece.
pub(super) fn covers(curve: &Curve, side: &Piece, piece: &Piece, relative: &Q) -> bool {
    let tolerance = relative * &curve.size2;
    let ([a, b], ends) = (side.ends(), piece.ends());
    // Advance from `x` to `y` along the curve, times its size.
    let advance = |x: &Point, y: &Point| match &curve.support {
        Support::Line(_) => dot(
            &sub(y, x),
            &sub(&point(&curve.net[2]), &point(&curve.net[0])),
        ),
        Support::Circle(c) => {
            let centre = c.centre();
            cross2(&sub(x, &centre), &sub(y, &centre))
        }
    };
    let (a, b) = if advance(&a, &b).is_negative() {
        (b, a)
    } else {
        (a, b)
    };
    let least = -tolerance;
    ends.iter()
        .all(|x| advance(&a, x) >= least && advance(x, &b) >= least)
}
