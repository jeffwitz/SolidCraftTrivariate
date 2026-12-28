//! Chords may suggest incidences, never a replacement for a design curve.
use super::*;

pub(super) fn present(sketch: &Sketch) -> bool {
    std::iter::once(&sketch.outer)
        .chain(sketch.operations.iter().map(|op| &op.contour))
        .flat_map(|l| &l.spans)
        .any(|s| !s.exact_line || s.controls.len() != 2)
}

/// An incident segment must leave the entire control cone at the shared
/// endpoint. Otherwise demand strict separation from the closed hull. The
/// straight-line homotopy to the chord then preserves open-cut membership.
pub(super) fn clears(a: &P, b: &P, controls: &[H]) -> bool {
    let mut points: Vec<_> = controls.iter().map(affine).collect();
    if points[0] == *a || points[0] == *b {
        points.reverse();
    }
    let end = points.last().unwrap();
    if end == a || end == b {
        let other = if end == a { b } else { a };
        curved_skeleton::joint(&points, &[end.clone(), other.clone()])
    } else {
        curved_skeleton::separated(&curved_skeleton::hull(points), &[a.clone(), b.clone()])
    }
}

pub(super) fn reserves(sketch: &Sketch) -> Result<Vec<Support>, &'static str> {
    if !present(sketch) {
        return Ok(sketch_corner_supports::supports(
            &curved_skeleton::support_job(sketch)?,
        ));
    }
    curved_skeleton::choose_scale(sketch)?;
    let outer = &sketch.outer.spans;
    if outer.iter().any(|s| !s.exact_line || s.controls.len() != 2) {
        let parts: Vec<_> = outer
            .iter()
            .enumerate()
            .map(|(i, s)| (s.controls.clone(), i, unit()))
            .collect();
        if !(0..parts.len()).all(|i| coons::smooth_at(&parts, i)) {
            return Err("curved stock with true corners needs curved reserves");
        }
        return Ok(vec![]);
    }
    let job = curved_skeleton::endpoint_job(sketch)?;
    let supports = sketch_corner_supports::nonorthogonal_supports(&job);
    let scale = 2 * sketch_corner_supports::SUPPORT_GRID;
    for s in &supports {
        let triangle = [s.o, s.a, s.b].map(|p| p.map(|x| Q::new(x.into(), scale.into())));
        for span in sketch.operations.iter().flat_map(|op| &op.contour.spans) {
            if span.controls.len() <= 2 {
                continue;
            }
            let hull = curved_skeleton::hull(span.controls.iter().map(affine).collect());
            if !curved_skeleton::separated(&hull, &triangle) {
                return Err("uncertified curved clearance at a reserved stock corner");
            }
        }
    }
    Ok(supports)
}

pub(super) fn search(mut search: Search<'_>, original: &[Contour]) -> Result<Selected, Refusal> {
    for (i, p) in proposals(original, cuts::Placement::Rays).enumerate() {
        search.offer(Proposal::Original, i, p);
    }
    let mut stop = slides(&mut search, original);
    // Propose whole wall pairs by endpoint incidence only. Only the stock
    // (straight edges) may acquire a new site in a chord-based proposal.
    if original.len() > 2
        && original[0]
            .pieces
            .iter()
            .all(|p| p.controls.len() == 2 && p.source.is_none() && !p.corner_profile)
    {
        let mut chords = original.to_vec();
        for p in chords[1..].iter_mut().flat_map(|c| &mut c.pieces) {
            p.controls = segment(&affine(&p.controls[0]), &affine(p.controls.last().unwrap()));
        }
        let offers = bridges::propose(
            &chords,
            &search.basis,
            &search.world.height,
            &search.supports,
        );
        if offers.limited {
            stop = Stop::BudgetReached;
        }
        for (i, candidate) in offers.layouts.into_iter().enumerate() {
            let input = candidate.and_then(|mut layout| {
                if layout.contours[1..] != chords[1..] {
                    return Err("bridge requires a new site on a chord");
                }
                layout.contours[1..].clone_from_slice(&original[1..]);
                Ok(layout)
            });
            search.offer(Proposal::Bridge, i, input);
        }
    }
    search.finish(stop)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    #[test]
    fn chord_crossing_is_not_certified_by_its_endpoint_chord() {
        // B(t) = (2t, 4t(1-t)): the curved span crosses y=1, while
        // its endpoint chord y=0 does not.
        let controls = vec![[q(0), q(0), q(1)], [q(1), q(2), q(1)], [q(2), q(0), q(1)]];
        let a = [q(0), q(1)];
        let b = [q(2), q(1)];
        assert_ne!(controls[0][1], a[1]);
        assert_ne!(controls[2][1], a[1]);
        let midpoint = [q(1), q(1)];
        assert!(a[0] <= midpoint[0] && midpoint[0] <= b[0]);
        assert_eq!(midpoint[1], a[1]);
        assert!(!clears(&a, &b, &controls));
    }
}
