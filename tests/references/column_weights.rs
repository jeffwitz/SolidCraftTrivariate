//! Independent denominator comparisons on the two native knot grids.
use num_traits::{One, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio, exact::bezier::Q, nurbs_body::NurbsBody,
    nurbs_interface::BoundaryRegion, nurbs_volume::NurbsVolume,
};
use std::collections::BTreeSet;

fn q(t: Ratio) -> Q {
    Q::new(t.numerator().into(), t.denominator().into())
}

struct Side<'a> {
    parent: &'a NurbsVolume,
    side: &'a BoundaryRegion,
    interval: [Q; 2],
    breaks: Vec<Q>,
}
impl<'a> Side<'a> {
    fn new(body: &'a NurbsBody, side: &'a BoundaryRegion, flip: bool) -> Self {
        let parent = body
            .parents
            .iter()
            .find(|p| p.id == side.parent_id)
            .unwrap();
        let k = 1 - side.axis;
        let mut interval = side.domain[0].map(q);
        if flip {
            interval.reverse()
        }
        let breaks: Vec<_> = parent.knots[k].iter().copied().map(q).collect();
        Self {
            parent,
            side,
            interval,
            breaks,
        }
    }
    fn marks(&self) -> Vec<Q> {
        let [a, b] = &self.interval;
        self.breaks
            .iter()
            .map(|t| (t - a) / (b - a))
            .filter(|x| *x > Q::zero() && *x < Q::one())
            .collect()
    }
    fn weight(&self, t: &Q) -> Q {
        let [a, b] = &self.interval;
        let u = a + t * (b - a);
        let (i, _) = self
            .breaks
            .windows(2)
            .enumerate()
            .find(|(_, w)| w[0] < w[1] && w[0] <= u && u <= w[1])
            .unwrap();
        let p = self.parent;
        let axis = self.side.axis;
        let degree = p.degrees[1 - axis];
        let mut weights: Vec<_> = (0..=degree)
            .map(|j| {
                let mut k = [0, 0];
                k[axis] = if self.side.upper {
                    p.shape[axis] - 1
                } else {
                    0
                };
                k[1 - axis] = i - degree + j;
                Q::from_integer(p.controls[(k[0] * p.shape[1] + k[1]) * p.shape[2]][3].into())
            })
            .collect();
        // Scalar de Boor recursion also covers smooth inserted knots.
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                let k = i - degree + j;
                let alpha =
                    (&u - &self.breaks[k]) / (&self.breaks[k + degree + 1 - r] - &self.breaks[k]);
                weights[j] = (Q::one() - &alpha) * &weights[j - 1] + alpha * &weights[j];
            }
        }
        weights[degree].clone()
    }
}

// Proportionality is a polynomial identity on each common span.
// Test degree+1 distinct points, retaining one ratio across all spans.
pub fn verify(body: &NurbsBody) {
    for f in &body.interfaces {
        if f.first.parent_id.split('/').next() != f.second.parent_id.split('/').next() {
            continue;
        }
        assert!(!f.orientation.swap && !f.orientation.flip_second);
        assert!(proportional(body, f));
    }
}

pub fn proportional(
    body: &NurbsBody,
    f: &solidcraft_trivariate::nurbs_interface::VolumeInterface,
) -> bool {
    let a = Side::new(body, &f.first, false);
    let b = Side::new(body, &f.second, f.orientation.flip_first);
    let degree = a.parent.degrees[1 - a.side.axis].max(b.parent.degrees[1 - b.side.axis]);
    let ratio = a.weight(&Q::zero()) / b.weight(&Q::zero());
    let mut knots = BTreeSet::from([Q::zero(), Q::one()]);
    knots.extend(a.marks());
    knots.extend(b.marks());
    for w in knots.into_iter().collect::<Vec<_>>().windows(2) {
        for i in 0..=degree {
            let t = &w[0] + (&w[1] - &w[0]) * Q::new(i.into(), degree.into());
            if a.weight(&t) != &ratio * b.weight(&t) {
                return false;
            }
        }
    }
    true
}
