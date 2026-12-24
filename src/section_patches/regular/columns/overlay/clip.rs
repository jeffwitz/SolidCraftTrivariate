//! A transverse line of a convex cutter can split the entire convex stock
//! when every other cutter half-plane strictly contains the stock.
use super::*;
use curved_skeleton::Span;

fn convex(outline: &Loop) -> Result<Vec<P>> {
    if outline
        .spans
        .iter()
        .any(|s| !s.exact_line || s.controls.len() != 2)
    {
        return Err("unresolved curved crossing".into());
    }
    let pts: Vec<_> = outline
        .spans
        .iter()
        .map(|s| affine(&s.controls[0]))
        .collect();
    let positive = planar::signed_area(&pts).is_positive();
    for (i, p) in pts.iter().enumerate() {
        let j = (i + 1) % pts.len();
        for (k, q) in pts.iter().enumerate() {
            if k != i && k != j {
                let d = planar::orient(p, &pts[j], q);
                if d.is_zero() || d.is_positive() != positive {
                    return Err("strict convexity required".into());
                }
            }
        }
    }
    Ok(pts)
}

fn piece(source: &Span, a: &P, b: &P) -> Result<Span> {
    let p = affine(&source.controls[0]);
    let v = planar::sub(&affine(&source.controls[1]), &p);
    let at = |x: &P| planar::dot(&planar::sub(x, &p), &v) / planar::dot(&v, &v);
    let interval = [at(a), at(b)];
    if interval[0] == interval[1] || interval.iter().any(|t| t < &Q::zero() || t > &Q::one()) {
        return Err("invalid clipped interval".into());
    }
    Ok(Span {
        controls: segment(a, b),
        source: Some(SourceRef {
            span_index: 0,
            interval,
        }),
        ..source.clone()
    })
}

fn half(stock: &Loop, line: &Span, dist: &[Q], inside: bool) -> Result<Loop> {
    let mut spans = vec![];
    for (i, s) in stock.spans.iter().enumerate() {
        let (p, q) = (affine(&s.controls[0]), affine(&s.controls[1]));
        let (a, b) = (&dist[i], &dist[(i + 1) % dist.len()]);
        if a.is_positive() == b.is_positive() {
            if inside == a.is_positive() {
                spans.push(s.clone())
            }
        } else {
            let hit = planar::lerp(&p, &q, &(a / (a - b)));
            spans.push(if inside == a.is_positive() {
                piece(s, &p, &hit)?
            } else {
                piece(s, &hit, &q)?
            });
        }
    }
    let gaps: Vec<_> = (0..spans.len())
        .filter(|&i| spans[i].controls[1] != spans[(i + 1) % spans.len()].controls[0])
        .collect();
    let [i] = gaps[..] else {
        return Err("ambiguous separator".into());
    };
    let side = piece(
        line,
        &affine(&spans[i].controls[1]),
        &affine(&spans[(i + 1) % spans.len()].controls[0]),
    )?;
    spans.insert(i + 1, side);
    Ok(Loop {
        spans,
        recipe_id: stock.recipe_id.clone(),
    })
}

pub(super) fn strip(input: Sketch) -> Result<Plan> {
    let [op] = &input.operations[..] else {
        return Err("unresolved contour intersections".into());
    };
    if op.add {
        return Err("addition crosses stock".into());
    }
    let stock = convex(&input.outer)?;
    let cut = convex(&op.contour)?;
    let sign = planar::signed_area(&cut).signum();
    let mut events = vec![];
    for (i, a) in cut.iter().enumerate() {
        let b = &cut[(i + 1) % cut.len()];
        let d: Vec<_> = stock
            .iter()
            .map(|p| &sign * planar::orient(a, b, p))
            .collect();
        if d.iter().any(Zero::is_zero) || !d.iter().any(Signed::is_positive) {
            return Err("non-transverse cutter".into());
        }
        if d.iter().any(Signed::is_negative) {
            events.push((i, d));
        }
    }
    let [(i, d)] = events.as_slice() else {
        return Err("expected one separating edge".into());
    };
    let line = &op.contour.spans[*i];
    let mut columns = vec![];
    let mut shared = BTreeSet::new();
    for inside in [false, true] {
        let Some(b) = band(&input, if inside { vec![op] } else { vec![] })? else {
            continue;
        };
        let outline = half(&input.outer, line, d, inside)?;
        if inside {
            shared.insert(line.entity_id.clone());
        }
        columns.push(cell(outline, vec![], b))
    }
    Ok((columns, shared))
}
