//! A construction circle can witness contact in the interior of a
//! finite material line. Fit only its matching complete generated disk.
//! No selected endpoint, line, centre, height or neighbouring arc moves.
use super::*;

pub(super) fn radial(h: &guide::Interior) -> P {
    planar::sub(&h.at, &h.center)
}

fn limit(h: &guide::Interior) -> Result<Q> {
    let r2 = norm(&radial(h));
    if r2.is_zero() || !h.radius.is_positive() {
        return Err("zero radius at interior contact".into());
    }
    // min(r, d² / r) <= d. Bound |r-d| using the difference of
    // squares without rounding a square root or a unit normal.
    let lower = h.radius.clone().min(&r2 / &h.radius);
    let distance = (&r2 - h.radius.pow(2)).abs() / (&h.radius + lower);
    if distance.pow(2) > relative().pow(2) * h.local2.clone().min(r2) {
        return Err("interior contact exceeds its local radius budget".into());
    }
    Ok(distance)
}

/// The affected annulus can meet only its owner and the guiding line.
/// Both ends of the line stay strictly outside the larger disk. This
/// also isolates the modification from a second profile enclosure.
fn clearance(features: &[Feature], h: &guide::Interior) -> Result<()> {
    let mut order = [h.radius.pow(2), norm(&radial(h))];
    order.sort();
    let [small, large] = order;
    for f in features {
        for (path, &active) in f.loops.iter().zip(&f.selected) {
            if !active {
                continue;
            }
            for s in &path.spans {
                if h.arcs.contains(&s.entity_id) {
                    continue;
                }
                let pad = f.enclosures.get(&s.entity_id);
                if s.entity_id == h.line {
                    if pad.is_some()
                        || ends(s)
                            .iter()
                            .any(|p| norm(&planar::sub(p, &h.center)) <= large)
                    {
                        return Err("guide does not separate both line ends".into());
                    }
                    continue;
                }
                let hull = placement::profile_hull(s, pad);
                if !hull
                    .iter()
                    .all(|p| norm(&planar::sub(p, &h.center)) < small)
                    && !placement::outside(&hull.iter().collect::<Vec<_>>(), &h.center, &large)
                {
                    return Err("unproved clearance of a tangent circle adjustment".into());
                }
            }
        }
    }
    Ok(())
}

pub(super) fn apply(
    features: &[Feature],
    loops: &mut [Loop],
    ids: &[usize],
    guides: &guide::Guides,
) -> Result<Option<Q>> {
    let Some(h) = guides.interior.iter().find(|h| !h.exact()) else {
        return Ok(None);
    };
    if guides.interior.len() != 1 || !guides.endpoints.is_empty() {
        return Err("coupled interior tangent adjustments".into());
    }
    if !features[ids[h.disk]].add || contact::generated(features).nth(h.disk) != Some(true) {
        return Err("interior adjustment requires a complete added disk".into());
    }
    let bound = limit(h)?;
    clearance(features, h)?;
    let v = radial(h);
    let path = &mut loops[h.disk];
    let c = &h.center;
    if contact::disk(path) != Some((c.clone(), h.radius.pow(2))) {
        return Err("changed interior tangent support".into());
    }
    // A positive similarity maps a rational circle onto another
    // rational circle even when the ratio of radii is irrational.
    let start = planar::sub(&ends(&path.spans[0])[0], c);
    let target = [v[1].clone(), -&v[0]];
    let a = planar::dot(&start, &target) / h.radius.pow(2);
    let b = planar::cross2(&start, &target) / h.radius.pow(2);
    contact::similarity(path, c, &a, &b, norm(&v))?;
    Ok(Some(bound))
}
