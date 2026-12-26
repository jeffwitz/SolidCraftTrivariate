//! Candidate separation when neither coordinate projection has a gap.
//! Work only on straight outer walls so line hits remain exact.
use super::*;
use crate::exact::{bezier, planar};
use num_traits::Signed;
type Bounds = [[Q; 2]; 2];

fn centre(b: &Bounds) -> P {
    std::array::from_fn(|k| (&b[k][0] + &b[k][1]) / Q::from_integer(2.into()))
}

// Tighten convex bounds for the separator only. Do not insert knots
// into the authored wall or propagate them to neighbouring columns.
fn bounds(c: &Contour, origin: &P, axis: &P) -> Option<[Q; 2]> {
    let mut ends: Option<[Q; 2]> = None;
    for piece in &c.pieces {
        let mut nets = vec![piece.controls.clone()];
        if piece.controls.len() > 2 {
            for _ in 0..3 {
                nets = nets
                    .into_iter()
                    .flat_map(|p| {
                        let (a, b) = bezier::split(&p, &Q::new(1.into(), 2.into()));
                        [a, b]
                    })
                    .collect();
            }
        }
        for h in nets.iter().flatten() {
            let v = dot(&sub(&affine(h), origin), axis);
            ends = Some(match ends {
                None => [v.clone(), v],
                Some([lo, hi]) => [lo.min(v.clone()), hi.max(v)],
            });
        }
    }
    ends
}

fn trace(
    cs: &mut [Contour],
    cuts: &mut Vec<Cut>,
    anchor: &P,
    axis: &P,
) -> Result<(), &'static str> {
    let normal = [-axis[1].clone(), axis[0].clone()];
    let mut found = vec![];
    for d in [normal.clone(), normal.map(|x| -x)] {
        let Some((cut, hit)) = cast(cs, cuts, anchor, &d) else {
            return Err("missing projected separator end");
        };
        let step = sub(&cut.to, anchor);
        if hit.is_some_and(|i| i != 0) || !dot(&step, axis).is_zero() || dot(&step, &d) <= Q::zero()
        {
            return Err("obstructed separator");
        }
        found.push(cut);
    }
    cuts.extend(found);
    Ok(())
}

pub(super) fn split(
    cs: &mut [Contour],
    cuts: &mut Vec<Cut>,
    group: &[usize],
    boxes: &[Bounds],
    placement: Placement,
) -> Result<(), &'static str> {
    let centres: Vec<_> = boxes.iter().map(centre).collect();
    let mut choices = vec![];
    for (i, p) in centres.iter().enumerate() {
        for (j, q) in centres.iter().enumerate().skip(i + 1) {
            let d = sub(q, p);
            let n = dot(&d, &d);
            if !n.is_zero() {
                choices.push((n, i, j))
            }
        }
    }
    choices.sort();
    // Try the closest pairs first. Require a strict gap for the entire
    // group and a seed on the segment between the two generating sites.
    for (_, i, j) in choices.into_iter().take(16) {
        let a = &centres[i];
        let b = &centres[j];
        let delta = sub(b, a);
        let d = if placement == Placement::Diagonal {
            delta.clone().map(|q| q.signum())
        } else {
            delta.clone()
        };
        let n = dot(&delta, &d);
        let mut spans = group
            .iter()
            .map(|&id| bounds(&cs[id], a, &d).map(|p| (p, id)).ok_or("empty tool"))
            .collect::<Result<Vec<_>, _>>()?;
        spans.sort();
        let mut reach = Q::zero();
        for k in 1..spans.len() {
            reach = reach.max(spans[k - 1].0[1].clone());
            let end = spans[k].0[0].clone().min(n.clone());
            if reach >= end {
                continue;
            }
            let midpoint = (&reach + &end) / Q::from_integer(2.into());
            for denom in 2..=128 {
                let den = Q::from_integer(denom.into());
                let t = (&midpoint * &den / &n).round() / den;
                let at = &t * &n;
                if at <= reach || at >= end {
                    continue;
                }
                trace(cs, cuts, &planar::lerp(a, b, &t), &d)?;
                for side in [&spans[..k], &spans[k..]] {
                    separate(cs, cuts, side.iter().map(|x| x.1).collect(), placement)?;
                }
                return Ok(());
            }
        }
    }
    Err("section_patches_holes_not_separable")
}
