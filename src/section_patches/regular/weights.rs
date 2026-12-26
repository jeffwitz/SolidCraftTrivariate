//! Synchronize homogeneous endpoint values before chart construction.
//! A curved edge fixes a ratio. A straight cut has a free positive
//! linear multiplier that does not alter its affine parameterization.
use super::*;
use crate::exact::bezier::{multiply_linear, remove_common_factor};

pub(super) fn straight(a: &P, b: &P, wa: &Q, wb: &Q) -> Result<Vec<H>, &'static str> {
    let mut net = segment(a, b);
    if wa != wb {
        return multiply_linear(&net, wa, wb);
    }
    scale(&mut net, wa);
    Ok(net)
}
fn scale(net: &mut [H], factor: &Q) {
    for h in net {
        for coord in h {
            *coord *= factor
        }
    }
}
fn free(net: &[H]) -> bool {
    net.len() == 2 && net[0][2] == net[1][2]
}

#[derive(Clone, Copy)]
pub(super) enum Anchor {
    Mid,
    Low,
    High,
}

fn values(arr: &Arrangement, anchor: Anchor) -> Result<Vec<Q>, &'static str> {
    let mut arcs = vec![vec![]; arr.nodes.len()];
    for e in &arr.edges {
        let p = &e.controls;
        if free(p) {
            continue;
        }
        let a = &p[0][2];
        let b = &p.last().ok_or("empty side")?[2];
        if a <= &Q::zero() || b <= &Q::zero() {
            return Err("nonpositive endpoint weight");
        }
        arcs[e.from].push((e.to, b / a));
        arcs[e.to].push((e.from, a / b));
    }
    let mut w = vec![Q::zero(); arcs.len()];
    for root in 0..arcs.len() {
        if !w[root].is_zero() {
            continue;
        }
        w[root] = Q::one();
        let mut todo = vec![root];
        let mut chain = vec![];
        let (mut lo, mut hi) = (Q::one(), Q::one());
        while let Some(i) = todo.pop() {
            chain.push(i);
            lo = lo.min(w[i].clone());
            hi = hi.max(w[i].clone());
            for (j, ratio) in &arcs[i] {
                let target = &w[i] * ratio;
                if w[*j].is_zero() {
                    w[*j] = target;
                    todo.push(*j)
                } else if w[*j] != target {
                    return Err("incompatible closed weight cycle");
                }
            }
        }
        // Scale from intrinsic extrema, independently of traversal.
        let factor = match anchor {
            Anchor::Mid => Q::from_integer(2.into()) / (lo + hi),
            Anchor::Low => lo.recip(),
            Anchor::High => hi.recip(),
        };
        for i in chain {
            w[i] *= &factor
        }
    }
    Ok(w)
}

pub(super) fn align(arr: &mut Arrangement, anchor: Anchor) -> Result<(), &'static str> {
    for e in &mut arr.edges {
        e.controls = remove_common_factor(&e.controls)
    }
    let w = values(arr, anchor)?;
    for e in &mut arr.edges {
        let (a, b) = (&w[e.from], &w[e.to]);
        if free(&e.controls) {
            e.controls = straight(&arr.nodes[e.from], &arr.nodes[e.to], a, b)?;
        } else {
            let k = a / &e.controls[0][2];
            scale(&mut e.controls, &k);
        }
        if e.controls.iter().any(|p| p[2] <= Q::zero())
            || &e.controls[0][2] != a
            || &e.controls.last().unwrap()[2] != b
        {
            return Err("unproved edge gauge");
        }
    }
    Ok(())
}
