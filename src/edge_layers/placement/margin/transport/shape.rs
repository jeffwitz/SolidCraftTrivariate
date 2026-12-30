//! Insert the same three guide intervals on each free axial fibre.
//! They live only in the analysis copy. Neither the requested size nor
//! the source topology is a fit parameter.
use super::*;

/// A shared entry can have a different size at each rim. Use the
/// actual wall at each end before interpolating the displacement. The
/// sheet supplies its own profile coordinate (no guide index).
fn target(grid: &Grid, slot: Slot, pt: &Point3, guide: Option<usize>) -> Point3 {
    let factor = |job: &Job| match guide {
        None => Q::one(),
        Some(0) => job.treatment.d.clone(),
        Some(_) => grid.setback(&job.treatment.d),
    };
    match &grid.jobs[&slot].motion {
        Motion::Slide(_) => {
            // Opposite rails can use one guide. Only controls on the chosen
            // planar side move, irrespective of how many rails own the entry.
            let axis = 3 - slot.0;
            let mut out = from_fn(|_| Q::zero());
            for top in [false, true] {
                if pt[axis] == grid.limits[axis][top as usize]
                    && grid.jobs.contains_key(&(slot.0, slot.1, Some(top)))
                {
                    out[axis] = inward(top) * factor(&grid.jobs[&(slot.0, slot.1, Some(top))]);
                }
            }
            out
        }
        Motion::Radial { center, radius } => from_fn(|j| {
            if j == slot.0 || grid.limits[j].contains(&pt[j]) {
                Q::zero()
            } else {
                (&pt[j] - &center[j]) / radius * factor(&grid.jobs[&slot])
            }
        }),
    }
}

// Across a seam represented with different degrees on either side,
// use a single affine function of each projected coordinate. Freeze
// guides belonging to intersecting entry planes at the material corners.
fn displacement(
    c: &Patch,
    grid: &Grid,
    k: usize,
    cut: usize,
    base: Index,
    active: &[bool; 3],
    slot: Slot,
    p: &Point3,
) -> Point3 {
    let mut v = target(grid, slot, p, Some(cut));
    for a in tangents(k) {
        let degree = c.parent.degrees[a];
        if degree == 1 {
            continue;
        }
        let [a, b] = [false, true].map(|t| c.get(at(base, a, end(c.parent.shape, a, t))));
        for j in tangents(slot.0) {
            if a[j] == b[j] || (!grid.limits[j].contains(&a[j]) && !grid.limits[j].contains(&b[j]))
            {
                continue;
            }
            let t = (&p[j] - &a[j]) / (&b[j] - &a[j]);
            if (Q::zero()..=Q::one()).contains(&t) {
                let [left, right] = [a, b].map(|q| target(grid, slot, q, Some(cut))[j].clone());
                v[j] = &left + (&right - &left) * t;
            }
        }
    }
    for j in 0..3 {
        if active[j] {
            v[j] = Q::zero();
        }
    }
    v
}

fn control(c: &Patch, grid: &Grid, shape: Index, i: Index) -> H {
    let mut base = from_fn(|k| i[k].min(c.parent.shape[k] - 1));
    let mut fixed = [false; 3];
    let mut shifts = vec![];
    for (&(k, front), &slot) in &c.entries {
        let cut = end(shape, k, front).abs_diff(i[k]);
        if cut <= 3 {
            base[k] = front as usize;
            fixed[slot.0] = true;
            shifts.push((k, slot, cut));
        }
    }
    let mut p = c.get(base).clone();
    for &(_, slot, cut) in &shifts {
        p[slot.0] += inward(slot.1) * fraction(cut as i64, 3) * &grid.reach;
    }
    let mut u = p.clone();
    for (k, slot, cut) in shifts {
        if cut == 3 {
            continue;
        }
        let v = displacement(c, grid, k, cut, base, &fixed, slot, &p);
        for j in 0..3 {
            u[j] += &v[j];
        }
    }
    lift(&grid.world(&u)).map(|a| a * c.weight(base))
}

pub(super) fn core(c: &Patch, grid: &Grid) -> Result<Parent> {
    let p = c.parent;
    if c.entries.is_empty() {
        return Ok(p.clone());
    }
    let mut shape = p.shape;
    let mut knots = p.knots.clone();
    for &(k, _) in c.entries.keys() {
        shape[k] += 3;
        knots[k] = uniform_bezier_knots(shape[k], 1)?;
    }
    spline_tensor::control_count(shape).map_err(|_| "projected control budget")?;
    let net = coordinates(shape)
        .map(|i| control(c, grid, shape, i))
        .collect::<Vec<_>>();
    Parent::from_exact(p.id.clone(), p.degrees, knots, shape, &net)
        .map_err(|_| "unrepresentable projection core")
}

pub(super) fn sheet(c: &Patch, grid: &Grid, s: Landing, rails: &[Vec<H>; 2]) -> Result<Parent> {
    let p = c.parent;
    let (a, b) = (s.axis, s.wall);
    let mut shape = p.shape;
    let mut degrees = p.degrees;
    let mut knots = p.knots.clone();
    shape[a] = rails[0].len();
    degrees[a] = (shape[a] - 1) / 2;
    shape[b] = 2;
    degrees[b] = 1;
    for k in [a, b] {
        knots[k] = uniform_bezier_knots(shape[k], degrees[k])?;
    }
    spline_tensor::control_count(shape).map_err(|_| "projected sheet budget")?;
    let mut net = Vec::new();
    for i in coordinates(shape) {
        let base = s.station(i[s.along()], p);
        let trace = usize::from(i[b] != s.upper as usize);
        let h = &rails[trace][i[a].abs_diff(end(shape, a, s.front))];
        let mut pt = c.get(base).clone();
        let delta = target(grid, s.slot, &pt, None);
        for j in 0..3 {
            pt[j] += &delta[j] * &h[1] / &h[3];
        }
        pt[s.slot.0] += inward(s.slot.1) * &h[0] / &h[3];
        let weight = c.weight(base) * &h[3];
        net.push(lift(&grid.world(&pt)).map(|a| a * &weight))
    }
    Parent::from_exact(
        format!("margin/{}/{a}/{}/{}", s.side, usize::from(s.front), p.id),
        degrees,
        knots,
        shape,
        &net,
    )
    .map_err(|_| "unrepresentable projected sheet")
}
