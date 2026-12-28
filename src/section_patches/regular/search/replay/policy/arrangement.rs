//! Reconstruct wall pieces from the audited drawing. The policy never
//! supplies any wall control point or any substitute for a physical edge.
use super::*;

// The stored coordinates are local to the oriented authored span. A
// clockwise contour can have a decreasing source parameter interval.
fn subpiece(p: &Piece, lo: &Q, hi: &Q) -> Checked<Piece> {
    if lo < &Q::zero() || lo >= hi || hi > &Q::one() {
        return Err(BAD);
    }
    if lo.is_zero() && hi.is_one() {
        return Ok(p.clone());
    }
    if let Some((span, [a, b])) = &p.source {
        let controls = crate::exact::bezier::restrict(&p.controls, lo, hi)?;
        let interval = [lo, hi].map(|t| a + t * (b - a));
        return Ok(Piece {
            controls,
            source: Some((*span, interval)),
            ..p.clone()
        });
    }
    if p.controls.len() != 2 || p.corner_profile {
        return Err(BAD);
    }
    let [a, b] = [0, 1].map(|i| affine(&p.controls[i]));
    Ok(Piece {
        controls: segment(&planar::lerp(&a, &b, lo), &planar::lerp(&a, &b, hi)),
        ..p.clone()
    })
}

fn endpoint(p: &Piece, piece: &Piece) -> Checked<Q> {
    if let Some((id, [a, b])) = &p.source {
        let (source, [_, end]) = piece.source.as_ref().ok_or(BAD)?;
        if id != source || a == b {
            return Err(BAD);
        }
        return Ok((end - a) / (b - a));
    }
    if p.controls.len() != 2 || p.corner_profile {
        return Ok(Q::one());
    }
    let [a, b] = [0, 1].map(|i| affine(&p.controls[i]));
    let axis = usize::from(a[0] == b[0]);
    let end = affine(piece.controls.last().ok_or(BAD)?);
    Ok((&end[axis] - &a[axis]) / (&b[axis] - &a[axis]))
}

pub(super) fn walls(r: &Realization) -> Checked<Json> {
    let (original, _) = sections(&r.sketch).map_err(|_| BAD)?;
    let mut records = vec![];
    for (i, (whole, cut)) in original.iter().zip(&r.layout.contours).enumerate() {
        let mut pieces = vec![];
        let mut rest = cut.pieces.iter();
        for p in &whole.pieces {
            let mut start = Q::zero();
            while start < Q::one() {
                let piece = rest.next().ok_or(BAD)?;
                let t = endpoint(p, piece)?;
                if &subpiece(p, &start, &t)? != piece {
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
            let mut at = Q::zero();
            while !at.is_one() {
                let [id, l, h] = input.next().ok_or(BAD)?.items()? else {
                    return Err(BAD);
                };
                let end = read_q(h)?;
                if id.text()? != p.entity || read_q(l)? != at || end <= at || end > Q::one() {
                    return Err(BAD);
                }
                pieces.push(subpiece(p, &at, &end)?);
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
    incidence::validate(&layout)?;
    Ok(layout)
}
