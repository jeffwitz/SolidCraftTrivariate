//! Combine equal station intervals without breaking the parent maps.
use super::*;
use crate::exact::spline_tensor::control_count;

pub(super) fn join(mut sets: Vec<Vec<WideNurbsVolume>>) -> Result<Vec<WideNurbsVolume>> {
    if sets.len() == 1 {
        return Ok(sets.pop().unwrap());
    }
    (0..sets[0].len()).map(|i| concatenate(&sets, i)).collect()
}

fn concatenate(sets: &[Vec<WideNurbsVolume>], i: usize) -> Result<WideNurbsVolume> {
    let p = &sets[0][i];
    let d = p.degrees[0];
    let mut shape = p.shape;
    shape[0] = sets.len() * d + 1;
    let count = control_count(shape).map_err(|_| "rounded section exceeds control budget")?;
    let row = shape[1] * shape[2];
    let mut net = Vec::with_capacity(count);
    let mut knots = p.knots.clone();
    knots[0].truncate(d + 1);
    let mut cuts = vec![];
    for (j, parents) in sets.iter().enumerate() {
        let span = &parents[i];
        if span.degrees != p.degrees || span.shape != p.shape {
            return Err("incompatible section span degrees");
        }
        // The inner layer is polynomial and had weight one before
        // per-volume normalization. Restore precisely that common gauge.
        let unit = span.controls[span.shape[2] - 1][3];
        let h: Vec<H> = span
            .controls
            .iter()
            .map(|c| c.map(|x| Q::new(x.into(), unit.into())))
            .collect();
        if j > 0 {
            if net[net.len() - row..] != h[..row] {
                return Err("noncoincident section knot");
            }
            let t = Ratio::new(j as i128, sets.len() as i128)?;
            cuts.push(t);
            knots[0].extend(vec![t; d]);
            net.extend_from_slice(&h[row..]);
        } else {
            net = h;
        }
    }
    knots[0].extend(vec![Ratio::one(); d + 1]);
    let mut p = WideNurbsVolume::from_exact(p.id.clone(), p.degrees, knots, shape, &net)
        .map_err(|_| "joined rolling section exceeds storage")?;
    for t in cuts {
        // The shared operator verifies the inverse by exact reinsertion.
        p = p
            .remove_knot(0, t, d - 1)
            .map_err(|_| "unverified C1 station knot")?;
    }
    Ok(p)
}
