//! Exact dihedral sign on a whole rational span. The neighbouring control
//! row supplies the inward derivative up to a positive degree factor.
use super::{Face, Result, Turn};
use crate::{
    bracket::BezierBlock,
    exact::{
        bezier::Q,
        polynomial::{self as p, Polynomial as P},
        spline_tensor,
    },
};
use num_traits::Signed;
use std::array::from_fn;

type Side<'a> = (&'a BezierBlock<Q>, Face);
type Direction = [P; 3];

fn strip((b, q): Side, i: usize, reverse: bool) -> (Direction, Direction) {
    let start = q[i];
    let end = q[(i + 1) % 4];
    let axis = (start ^ end).trailing_zeros() as usize;
    let inward = (start ^ q[(i + 3) % 4]).trailing_zeros() as usize;
    let d = b.degrees;
    let row = |next: bool| -> [P; 4] {
        let controls = (0..=d[axis])
            .map(|t| {
                let mut j = from_fn(|a| d[a] * ((start >> a) & 1));
                j[axis] = if (j[axis] == 0) ^ reverse {
                    t
                } else {
                    d[axis] - t
                };
                if next {
                    j[inward] = j[inward].abs_diff(1);
                }
                &b.controls[spline_tensor::index(d.map(|n| n + 1), j)]
            })
            .collect::<Vec<_>>();
        from_fn(|k| {
            p::bernstein_to_power(&controls.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
        })
    };
    let h = row(false);
    let tangent = |d: [P; 4]| from_fn(|i| p::sub(&p::mul(&h[3], &d[i]), &p::mul(&h[i], &d[3])));
    (tangent(h.each_ref().map(p::derivative)), tangent(row(true)))
}

fn positive(v: &P) -> bool {
    p::power_to_bernstein(v, p::degree(v)).is_ok_and(|b| b.iter().all(Signed::is_positive))
}

pub(super) fn classify(a: Side, i: usize, b: Side, j: usize) -> Result<Turn> {
    let (t, u) = strip(a, i, false);
    let (_, v) = strip(b, j, true);
    let na = p::cross3(&t, &u);
    let det = p::dot3(&na, &v);
    if positive(&det) {
        return Ok(Turn::Reentrant);
    }
    let neg = |x: P| x.into_iter().map(|v| -v).collect();
    if positive(&neg(det.clone())) {
        return Ok(Turn::Convex);
    }
    if p::is_zero(&det) && positive(&neg(p::dot3(&na, &p::cross3(&t, &v)))) {
        return Ok(Turn::Smooth);
    }
    Err("zero-angle edge or unproved dihedral sign")
}
