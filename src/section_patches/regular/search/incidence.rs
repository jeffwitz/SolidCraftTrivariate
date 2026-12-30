//! Cut incidence shared by immutable policy decoding and curved proposals.
use super::*;

const BAD: &str = "invalid locked section policy";

// A strict gap between projected control hulls separates the complete
// curves and both chords. Include every control of a curved wall. A tie
// must still reach the existing joint and segment predicates.
fn enclosure(controls: &[H]) -> Option<[crate::exact::enclosure::I; 2]> {
    if controls.len() < 2 || controls.iter().any(|h| h[2] <= Q::zero()) {
        return None;
    }
    let pts: Vec<_> = controls.iter().map(affine).collect();
    Some(std::array::from_fn(|i| {
        crate::exact::enclosure::I::hull(pts.iter().map(|p| &p[i]))
    }))
}

// A junction is valid only when explicitly split on both sides. Midpoint
// parity proves the entire open cut is in material *after* excluding all
// other boundary contacts. The oriented face walk checks both half-edges.
pub(super) fn validate(layout: &ArrangementInput) -> Result<(), &'static str> {
    let arr = faces::arrangement(&layout.contours, &layout.cuts);
    let bounds: Vec<_> = arr.edges.iter().map(|e| enclosure(&e.controls)).collect();
    let mut neighbors = vec![vec![]; arr.nodes.len()];
    let polygons: Vec<Vec<_>> = layout
        .contours
        .iter()
        .map(|c| c.pieces.iter().map(|p| affine(&p.controls[0])).collect())
        .collect();
    for (i, e) in arr.edges.iter().enumerate() {
        if e.from == e.to {
            return Err(BAD);
        }
        neighbors[e.from].push(e.to);
        neighbors[e.to].push(e.from);
        if !matches!(e.origin, Origin::Cut) {
            continue;
        }
        let (a, b) = (&arr.nodes[e.from], &arr.nodes[e.to]);
        for (prev, other) in arr.edges[..i].iter().zip(&bounds) {
            if let (Some(x), Some(y)) = (&bounds[i], other) {
                if (0..2).any(|k| x[k].1 < y[k].0 || y[k].1 < x[k].0) {
                    continue;
                }
            }
            let (c, d) = (&arr.nodes[prev.from], &arr.nodes[prev.to]);
            if prev.controls.len() > 2 && !curves::clears(a, b, &prev.controls) {
                return Err("uncertified cut against curved wall");
            }
            let contact = if a == c {
                Some((a, b, d))
            } else if a == d {
                Some((a, b, c))
            } else if b == c {
                Some((b, a, d))
            } else if b == d {
                Some((b, a, c))
            } else {
                None
            };
            if let Some((p, x, y)) = contact {
                if planar::on_segment(p, x, y) || planar::on_segment(p, y, x) {
                    return Err(BAD);
                }
            } else if planar::segments_intersect(a, b, c, d) {
                return Err(BAD);
            }
        }
        let mid = planar::lerp(a, b, &Q::new(1.into(), 2.into()));
        if polygons
            .iter()
            .enumerate()
            .any(|(i, p)| planar::inside(p, &mid) != (i == 0))
        {
            return Err(BAD);
        }
    }
    if layout
        .designated
        .iter()
        .any(|p| !layout.cuts.iter().any(|c| *p == c.from || *p == c.to))
    {
        return Err(BAD);
    }
    let mut reached = BTreeSet::new();
    let mut stack = vec![0];
    while let Some(i) = stack.pop() {
        if reached.insert(i) {
            stack.extend(neighbors[i].iter().copied());
        }
    }
    if reached.len() != arr.nodes.len() || neighbors.iter().any(|v| v.len() < 2) {
        return Err(BAD);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(numerator: i64, denominator: i64) -> Q {
        Q::new(numerator.into(), denominator.into())
    }

    fn h(x: i64, y: i64) -> H {
        [
            Q::from_integer(x.into()),
            Q::from_integer(y.into()),
            Q::one(),
        ]
    }

    fn piece(controls: Vec<H>, entity: &str) -> Piece {
        Piece {
            controls,
            entity: entity.into(),
            corner_profile: false,
            source: None,
        }
    }

    #[test]
    fn rejects_cut_crossing_an_arc_while_avoiding_its_chord() {
        // B(t)=(2t,4t(1-t)); its chord is y=0. The cut y=4/5
        // has endpoints above the arc at x=1/2 and 3/2 (y=3/4),
        // but is below the arc at x=1 (y=1), so it exits the material.
        let cut = cuts::Cut {
            from: [q(1, 2), q(4, 5)],
            to: [q(3, 2), q(4, 5)],
        };
        let layout = ArrangementInput {
            contours: vec![Contour {
                pieces: vec![
                    piece(vec![h(0, 0), h(1, 2), h(2, 0)], "curved-bottom"),
                    piece(vec![h(2, 0), h(2, 2)], "right-wall"),
                    piece(vec![h(2, 2), h(0, 2)], "top-wall"),
                    piece(vec![h(0, 2), h(0, 0)], "left-wall"),
                ],
            }],
            cuts: vec![cut],
            designated: Default::default(),
        };
        assert_eq!(
            validate(&layout),
            Err("uncertified cut against curved wall")
        );
    }
}
