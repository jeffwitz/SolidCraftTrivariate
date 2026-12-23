//! Keep one polynomial per design leg. Choose its common matrix lattice
//! using the FINAL subdivision counts and the actual section numerators.
use super::*;
use num_integer::Integer;

// A sufficient bound before primitive reduction. Each restricted matrix
// coefficient is a convex combination of whole-leg coefficients. Use one
// grid across *all* legs and all parents; the encoder remains authoritative.
pub(super) fn grid(section: &RegularSection, parts: &[Segment], counts: &[usize]) -> Result<Q> {
    let mut support = [0, 0, 0].map(n);
    for h in section
        .unit_prism()
        .parents
        .iter()
        .flat_map(|p| p.controls.chunks_exact(2))
    {
        for (u, i) in support.iter_mut().zip([0, 1, 3]) {
            *u = n(h[0][i]).abs().max(u.clone());
        }
    }
    let magnitude = parts
        .iter()
        .flat_map(|s| &s.columns)
        .flat_map(|m| {
            let support = &support;
            (0..4).map(move |d| (0..3).map(|k| m[4 * k + d].abs() * &support[k]).sum::<Q>())
        })
        .max()
        .ok_or("empty station path")?;
    let capacity = (n(i64::MAX) / (magnitude + Q::one())).to_integer();
    if capacity.is_zero() {
        return Err(super::super::NET_OVERFLOW.into());
    }
    // Align simple initial legs, in particular rational quadrant and line
    // subdivisions, when their exact denominators fit. The actual error is
    // checked on the complete unrounded request, not estimated by grid size.
    let mut unit = num_bigint::BigInt::one();
    'prefix: for (s, &count) in parts.iter().zip(counts) {
        let m = num_bigint::BigInt::from(count);
        let factor = if s.columns.len() == 2 {
            &m * 2
        } else {
            &m * &m
        };
        let mut next = unit.clone();
        for v in s.columns.iter().flatten() {
            next = next.lcm(&(v.denom() * &factor));
            if next > capacity {
                break 'prefix;
            }
        }
        unit = next;
    }
    Ok(Q::from_integer((&capacity / &unit) * unit))
}

/// With integer lattice coordinates P,Q,R, choose Q-P = m A and
/// R-2Q+P = m² B. Subarc i then starts at P+2iA+i²B, with its middle
/// control displaced by A+iB. A line uses 2m for subsequent elevation.
pub(super) fn fit(section: &RegularSection, parts: &[Segment]) -> Result<Vec<Vec<Station>>> {
    let sizes = rigid::sizes(section);
    let counts: Vec<_> = parts
        .iter()
        .map(|p| rigid::partition(p, sizes.as_ref()).0)
        .collect();
    let grid = grid(section, parts, &counts)?;
    let mut last: Option<Station> = None;
    let mut out = Vec::new();
    for (s, count) in parts.iter().zip(counts) {
        let m = Q::from_integer(count.into());
        let snap = |a: &Station, b: &Station, step: &Q| {
            from_fn(|i| &a[i] + ((&b[i] - &a[i]) * &grid / step).round() * step / &grid)
        };
        let c = &s.columns;
        let first = last
            .take()
            .unwrap_or_else(|| from_fn(|i| (&c[0][i] * &grid).round() / &grid));
        let piece = if c.len() == 2 {
            // A line translates the incoming pose. Keep its axes and weight
            // constant, including after an inexact bend. Re-snapping those
            // columns can turn an affine clock into a rational one whose
            // two endpoint denominators overflow when sewn as a STEP line.
            let step = m * n(2);
            let mut end = first.clone();
            for i in 8..11 {
                end[i] += ((&c[1][i] - &c[0][i]) * &grid / &step).round() * &step / &grid;
            }
            vec![first, end]
        } else {
            let middle = snap(&first, &c[1], &m);
            let origin = from_fn(|i| n(2) * &middle[i] - &first[i]);
            let end = snap(&origin, &c[2], &m.pow(2));
            vec![first, middle, end]
        };
        last = piece.last().cloned();
        out.push(piece);
    }
    Ok(out)
}
