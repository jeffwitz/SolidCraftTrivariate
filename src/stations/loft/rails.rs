//! Equal gauges at every height make the axial clock physical. The
//! rational quarter and the affine edge share the same polynomial W.
use super::*;
use crate::exact::sweep;

fn direction(k: usize) -> Point {
    // A rational rotation near a diagonal, via tan(angle/2)=2/5.
    let t = n(2) / n(5);
    let d = Q::one() + t.pow(2);
    let mut p = [(t.pow(2) - Q::one()) / &d, -n(2) * t / d];
    for _ in 0..k % 4 {
        p = [-p[1].clone(), p[0].clone()]
    }
    p
}
fn arc(p: &Profile, k: usize) -> Vec<[Q; 3]> {
    let c = p.centre();
    let r = &p.bounds[1][0] - &c[0];
    let (a, b) = (direction(k), direction(k + 1));
    let mid = from_fn(|i| &a[i] + &b[i]);
    [a, mid, b]
        .into_iter()
        .zip([1, 1, 2])
        .map(|(v, w)| {
            [
                (&c[0] + &r * &v[0]) * n(w),
                (&c[1] + &r * &v[1]) * n(w),
                n(w),
            ]
        })
        .collect()
}
pub(super) fn edge(p: &Profile, k: usize, curved: bool) -> Result<Vec<[Q; 3]>> {
    let (a, b) = (p.corner(k), p.corner(k + 1));
    if !curved {
        return Ok([a, b].map(|[x, y]| [x, y, Q::one()]).into());
    }
    let [circle, line] = sweep::paired(&arc(p, k), &a, &b)?;
    Ok(if p.round { circle } else { line })
}
