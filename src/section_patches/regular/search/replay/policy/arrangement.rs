//! Reconstruct wall pieces from the audited drawing. The policy never
//! supplies any wall control point or any substitute for a physical edge.
use super::*;

pub(super) fn walls(r: &Realization) -> Checked<Json> {
    let (original, _) = sections(&r.sketch).map_err(|_| BAD)?;
    let mut records = vec![];
    for (i, (whole, cut)) in original.iter().zip(&r.layout.contours).enumerate() {
        let mut pieces = vec![];
        let mut rest = cut.pieces.iter();
        for p in &whole.pieces {
            let [a, b] = [0, 1].map(|j| affine(&p.controls[j]));
            let axis = usize::from(a[0] == b[0]);
            let mut start = Q::zero();
            while start < Q::one() {
                let piece = rest.next().ok_or(BAD)?;
                let end = affine(&piece.controls[1]);
                let t = (&end[axis] - &a[axis]) / (&b[axis] - &a[axis]);
                if affine(&piece.controls[0]) != planar::lerp(&a, &b, &start)
                    || piece.entity != p.entity
                    || t <= start
                    || t > Q::one()
                    || !planar::on_segment(&a, &b, &end)
                {
                    return Err(BAD);
                }
                pieces.push(Json::Array(vec![
                    text(&p.entity),
                    exact(&start)?,
                    exact(&t)?,
                ]));
                start = t;
            }
        }
        if rest.next().is_some() {
            return Err(BAD);
        }
        let (op, id) = owner(&r.sketch, i);
        records.push(object([
            ("operation", text(op)),
            ("contour", text(id)),
            ("pieces", Json::Array(pieces)),
        ]));
    }
    Ok(Json::Array(records))
}

fn owner(s: &Sketch, i: usize) -> (&str, &str) {
    if i == 0 {
        (&s.base_operation_id, &s.outer.recipe_id)
    } else {
        let op = &s.operations[i - 1];
        (&op.operation_id, &op.contour.recipe_id)
    }
}

pub(super) fn decode(sketch: &Sketch, policy: &Json) -> Checked<ArrangementInput> {
    let records = bounded(policy.field("walls")?)?;
    let mut remaining = MAX_EDGES;
    let (mut contours, _) = sections(sketch).map_err(|_| BAD)?;
    if records.len() != contours.len() {
        return Err(BAD);
    }
    for (i, (record, c)) in records.iter().zip(&mut contours).enumerate() {
        record.keys(&["operation", "contour", "pieces"])?;
        if (
            record.field("operation")?.text()?,
            record.field("contour")?.text()?,
        ) != owner(sketch, i)
        {
            return Err(BAD);
        }
        let items = bounded(record.field("pieces")?)?;
        remaining = remaining.checked_sub(items.len()).ok_or(LIMIT)?;
        let mut input = items.iter();
        let mut pieces = vec![];
        for p in &c.pieces {
            let [a, b] = [0, 1].map(|j| affine(&p.controls[j]));
            let mut at = Q::zero();
            while !at.is_one() {
                let [id, l, h] = input.next().ok_or(BAD)?.items()? else {
                    return Err(BAD);
                };
                let end = read_q(h)?;
                if id.text()? != p.entity || read_q(l)? != at || end <= at || end > Q::one() {
                    return Err(BAD);
                }
                let controls = segment(&planar::lerp(&a, &b, &at), &planar::lerp(&a, &b, &end));
                pieces.push(Piece {
                    controls,
                    ..p.clone()
                });
                at = end;
            }
        }
        if input.next().is_some() {
            return Err(BAD);
        }
        c.pieces = pieces;
    }
    let lines = bounded(policy.field("cuts")?)?;
    if lines.len() > remaining {
        return Err(LIMIT);
    }
    let mut cuts = Vec::new();
    for line in lines {
        let [from, to] = tuple(line, point)?;
        cuts.push(cuts::Cut { from, to });
    }
    let mut designated = BTreeSet::new();
    for p in bounded(policy.field("designated")?)? {
        if !designated.insert(point(p)?) {
            return Err(BAD);
        }
    }
    let layout = ArrangementInput {
        contours,
        cuts,
        designated,
    };
    validate(&layout)?;
    Ok(layout)
}

// A junction is valid only when explicitly split on both sides. Midpoint
// parity proves the entire open cut is in material *after* excluding all
// other boundary contacts. The oriented face walk checks both half-edges.
fn validate(layout: &ArrangementInput) -> Checked<()> {
    let arr = faces::arrangement(&layout.contours, &layout.cuts);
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
        for prev in &arr.edges[..i] {
            let (c, d) = (&arr.nodes[prev.from], &arr.nodes[prev.to]);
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
