//! Candidate separators between the curved rim and a group of holes,
//! or between two disjoint groups of curved rim pieces.
use super::*;

fn extent<'a>(nets: impl Iterator<Item = &'a Vec<H>>, dir: &P) -> Option<[Q; 2]> {
    let mut values = nets.flat_map(|p| p.iter().map(|h| dot(&affine(h), dir)));
    let first = values.next()?;
    Some(values.fold([first.clone(), first], |[a, b], v| {
        [a.min(v.clone()), b.max(v)]
    }))
}

// Every hole stays intact. A line crossing a vertex, following an edge
// or meeting a curved hull is never accepted as a separator.
fn chord(outer: &mut Contour, dir: &P, at: &Q) -> Option<Cut> {
    let mut hits = vec![];
    for (i, p) in outer.pieces.iter().enumerate() {
        let [lo, hi] = extent(std::iter::once(&p.controls), dir)?;
        if &hi < at || &lo > at {
            continue;
        }
        let [a, b] = p.controls.as_slice() else {
            return None;
        };
        if a[2] != b[2] || &lo == at || &hi == at {
            return None;
        }
        let start = dot(&affine(a), dir);
        let end = dot(&affine(b), dir);
        hits.push((i, (at - &start) / (end - start)));
    }
    let [(i, a), (j, b)] = hits.as_slice() else {
        return None;
    };
    let to = split_piece(outer, *j, b);
    let from = split_piece(outer, *i, a);
    Some(Cut { from, to })
}

fn levels(contours: &[Contour], dir: &P) -> Vec<Q> {
    let mut spans: Vec<_> = contours[0]
        .pieces
        .iter()
        .filter(|p| p.controls.len() > 2)
        .filter_map(|p| extent(std::iter::once(&p.controls), dir))
        .collect();
    if spans.is_empty() {
        return vec![];
    }
    for l in &contours[1..] {
        if let Some(pair) = extent(l.pieces.iter().map(|p| &p.controls), dir) {
            spans.push(pair)
        }
    }
    spans.sort();
    let mut out = vec![];
    let mut end = spans[0][1].clone();
    for [a, b] in spans.into_iter().skip(1) {
        if a > end {
            // Prefer maximum clearance. Also admit the two thirds for
            // layouts whose midpoint produces a highly skewed corner.
            for (p, q) in [(1, 2), (1, 3), (2, 3)] {
                out.push(&end + (&a - &end) * Q::new(p.into(), q.into()));
            }
        }
        end = end.max(b);
    }
    out
}

pub(crate) fn layouts(contours: &[Contour]) -> Vec<(Vec<Contour>, Cut)> {
    let mut out = vec![];
    let mut directions: Vec<P> = vec![];
    for p in &contours[0].pieces {
        let [a, b] = p.controls.as_slice() else {
            continue;
        };
        let axis = sub(&affine(b), &affine(a));
        if dot(&axis, &axis).is_zero() || directions.iter().any(|d| cross(d, &axis).is_zero()) {
            continue;
        }
        directions.push(axis.clone());
        for at in levels(contours, &axis) {
            let mut cs = contours.to_vec();
            if let Some(cut) = chord(&mut cs[0], &axis, &at) {
                out.push((cs, cut))
            }
        }
    }
    out
}
