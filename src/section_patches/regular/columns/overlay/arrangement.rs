//! Oriented Boolean boundary of each occupied height band. Each open
//! atom has constant membership in every other simple input profile.
use super::*;
use crate::exact::{bezier, polynomial};
use curved_skeleton::Span;
pub(in crate::section_patches::regular::columns) mod ordered;
type Marks = Vec<Vec<BTreeSet<Q>>>;

fn reverse(s: &mut Span) {
    s.controls.reverse();
    if let Some(src) = &mut s.source {
        src.interval.reverse();
    }
}

fn orientation(input: &Sketch, outline: &Loop) -> Result<bool> {
    let proof = curved_skeleton::disjoint_boundaries(Sketch {
        outer: outline.clone(),
        operations: vec![],
        ..input.clone()
    })?;
    let pts: Vec<_> = proof
        .outer
        .spans
        .iter()
        .map(|s| affine(&s.controls[0]))
        .collect();
    let area = planar::signed_area(&pts);
    if area.is_zero() {
        return Err("zero orientation".into());
    }
    Ok(area.is_positive())
}

fn separated(a: &Span, b: &Span) -> bool {
    (0..2).any(|k| {
        let bounds = |s: &Span| {
            let p: Vec<_> = s.controls.iter().map(|h| &h[k] / &h[2]).collect();
            (
                p.iter().min().unwrap().clone(),
                p.into_iter().max().unwrap(),
            )
        };
        let (l, r) = bounds(a);
        let (u, v) = bounds(b);
        r < u || v < l
    })
}

fn intersections(line: &Span, curve: &Span, prev: &Span) -> Result<Vec<[Q; 2]>> {
    let [a, b] = line.controls.as_slice() else {
        return Err("unresolved curved pair".into());
    };
    if a[2] != b[2] {
        return Err("non-affine line clock".into());
    }
    let (p, q) = (affine(a), affine(b));
    let v = planar::sub(&q, &p);
    let len = planar::dot(&v, &v);
    if len.is_zero() {
        return Err("collapsed edge".into());
    }
    let side = |h: &[Q; 3]| planar::orient(&p, &q, &affine(h)) * &h[2];
    let d: Vec<_> = curve.controls.iter().map(side).collect();
    if d.iter().all(Signed::is_positive) || d.iter().all(Signed::is_negative) {
        return Ok(vec![]);
    }
    let mut hits = vec![];
    for t in polynomial::rational_crossings(&d).ok_or("unresolved or tangent crossing")? {
        if t.is_negative() || t > Q::one() {
            continue;
        }
        let pt = affine(&bezier::evaluate(&curve.controls, &t));
        let u = planar::dot(&planar::sub(&pt, &p), &v) / &len;
        if u.is_negative() || u > Q::one() {
            continue;
        }
        if u.is_zero() || u.is_one() {
            return Err("line vertex event".into());
        }
        if t.is_one() {
            continue;
        }
        if t.is_zero() {
            let jet = side(&prev.controls[prev.controls.len() - 2]);
            if &jet * &d[1] >= Q::zero() || curve.controls.len() == 2 {
                return Err("unproved knot event".into());
            }
        }
        hits.push([u, t]);
    }
    Ok(hits)
}

// Two curved profiles with overlapping control boxes can still be disjoint,
// for example a counterbore. Reuse the exact subdivision proof of nesting.
fn disjoint(input: &Sketch, loops: &[Loop], i: usize, j: usize) -> bool {
    // Only pay for a loop proof when the span path would refuse a pair.
    let overlaps = loops[i].spans.iter().any(|a| {
        a.controls.len() > 2
            && loops[j]
                .spans
                .iter()
                .any(|b| b.controls.len() > 2 && !separated(a, b))
    });
    overlaps
        && curved_skeleton::disjoint_boundaries(Sketch {
            outer: loops[i].clone(),
            operations: vec![Operation {
                contour: loops[j].clone(),
                ..input.operations[j - 1].clone()
            }],
            height: input.height.clone(),
            base_operation_id: input.base_operation_id.clone(),
        })
        .is_ok()
}

fn split_marks(input: &Sketch, loops: &[Loop]) -> Result<Marks> {
    let mut marks: Marks = loops
        .iter()
        .map(|l| vec![BTreeSet::from(unit()); l.spans.len()])
        .collect();
    let mut events = BTreeSet::new();
    for (i, a) in loops.iter().enumerate() {
        for (j, b) in loops.iter().enumerate().skip(i + 1) {
            if disjoint(input, loops, i, j) {
                continue;
            }
            for (m, x) in a.spans.iter().enumerate() {
                for (n, y) in b.spans.iter().enumerate() {
                    if separated(x, y) {
                        continue;
                    }
                    let (l, c, r, s) = if x.controls.len() == 2 {
                        (i, j, m, n)
                    } else {
                        (j, i, n, m)
                    };
                    let path = &loops[c].spans;
                    let line = &loops[l].spans[r];
                    let prev = &path[(s + path.len() - 1) % path.len()];
                    for [u, t] in intersections(line, &path[s], prev)? {
                        if !events.insert(affine(&bezier::evaluate(&line.controls, &u))) {
                            return Err("multiple contours at crossing".into());
                        }
                        marks[l][r].insert(u);
                        marks[c][s].insert(t);
                    }
                }
            }
        }
    }
    if events.is_empty() {
        return Err("no certified transverse events".into());
    }
    Ok(marks)
}

/// A strict inequality for the complete homogeneous control hull.
fn excludes(net: &[[Q; 3]], p: &P) -> bool {
    (0..2).any(|axis| {
        let side =
            |h: &[Q; 3]| crate::exact::projective::compare_weighted(&h[axis], &p[axis], &h[2]);
        let first = side(&net[0]);
        !first.is_eq() && net[1..].iter().all(|h| side(h) == first)
    })
}

// A chord has the same winding about p as the curve when their
// positive-weight control hull avoids p. Subdivide only the proof copy.
fn chords(net: &[[Q; 3]], p: &P, depth: usize, out: &mut Vec<P>) -> Result<()> {
    let a = affine(&net[0]);
    if net.len() == 2 {
        let b = affine(&net[1]);
        if planar::on_segment(&a, &b, p) {
            return Err("point on other contour".into());
        }
    } else if !excludes(net, p) {
        if depth == 0 {
            return Err("point classification unresolved".into());
        }
        let (l, r) = bezier::split(net, &Q::new(1.into(), 2.into()));
        chords(&l, p, depth - 1, out)?;
        return chords(&r, p, depth - 1, out);
    }
    out.push(a);
    Ok(())
}

fn inside(outline: &Loop, p: &P) -> Result<bool> {
    let mut poly = vec![];
    for s in &outline.spans {
        chords(&s.controls, p, 64, &mut poly)?
    }
    Ok(planar::inside(&poly, p))
}

fn atom(s: &Span, a: &Q, b: &Q) -> Result<Span> {
    let mut s = s.clone();
    let src = s.source.as_mut().ok_or("missing source clock")?;
    let [l, r] = &src.interval;
    src.interval = [a, b].map(|t| l + (r - l) * t);
    s.controls = bezier::restrict(&s.controls, a, b)?;
    s.exact_line &= s
        .controls
        .iter()
        .all(|h| affine(h).iter().all(Q::is_integer));
    Ok(s)
}

type Groups = BTreeMap<Band, BTreeMap<P, Span>>;
fn label(
    input: &Sketch,
    loops: &[Loop],
    i: usize,
    s: &Span,
    seen: &mut BTreeSet<usize>,
) -> Result<[Option<Band>; 2]> {
    let mid = affine(&bezier::evaluate(&s.controls, &Q::new(1.into(), 2.into())));
    let mut mask: Vec<_> = loops
        .iter()
        .enumerate()
        .map(|(j, l)| if i == j { Ok(false) } else { inside(l, &mid) })
        .collect::<Result<_>>()?;
    let mut sides = [None, None];
    for (left, side) in sides.iter_mut().enumerate() {
        mask[i] = left == 0;
        let mut ops = vec![];
        for (k, o) in input.operations.iter().enumerate() {
            if mask[k + 1] {
                if o.add && !mask[0] {
                    return Err("addition crosses stock".into());
                }
                if mask[0] {
                    seen.insert(k);
                    ops.push(o)
                }
            }
        }
        if mask[0] {
            *side = band(input, ops)?
        }
    }
    Ok(sides)
}

fn boundaries(input: &Sketch, loops: &[Loop], marks: Marks) -> Result<(Groups, BTreeSet<String>)> {
    let mut groups = Groups::new();
    let mut shared = BTreeSet::new();
    let mut seen = BTreeSet::new();
    for (i, outline) in marks.into_iter().enumerate() {
        for (j, set) in outline.into_iter().enumerate() {
            for w in set.into_iter().collect::<Vec<_>>().windows(2) {
                let mut s = atom(&loops[i].spans[j], &w[0], &w[1])?;
                let [left, right] = label(input, loops, i, &s, &mut seen)?;
                if left == right {
                    continue;
                }
                if left.is_some() && right.is_some() {
                    shared.insert(s.entity_id.clone());
                }
                for key in [left, right] {
                    if let Some(k) = key {
                        if groups
                            .entry(k)
                            .or_default()
                            .insert(affine(&s.controls[0]), s.clone())
                            .is_some()
                        {
                            return Err("ambiguous material continuation".into());
                        }
                    }
                    reverse(&mut s);
                }
            }
        }
    }
    if seen.len() != input.operations.len() {
        return Err("profile misses stock".into());
    }
    Ok((groups, shared))
}

fn cells(input: &Sketch, key: Band, mut edges: BTreeMap<P, Span>) -> Result<Vec<Column>> {
    let mut result = vec![];
    let mut holes = vec![];
    let mut label = 0;
    while let Some(first) = edges.keys().next().cloned() {
        let mut at = first.clone();
        let mut spans = vec![];
        loop {
            let s = edges.remove(&at).ok_or("open material boundary")?;
            at = affine(s.controls.last().unwrap());
            spans.push(s);
            if at == first {
                break;
            }
        }
        let outline = Loop {
            recipe_id: format!("region{label}"),
            spans: curved_skeleton::consistent_gauge(spans)?,
        };
        label += 1;
        if orientation(input, &outline)? {
            result.push(cell(outline, vec![], key.clone()));
        } else {
            holes.push(outline);
        }
    }
    for hole in holes {
        let pt = affine(&hole.spans[0].controls[0]);
        let mut owner: Option<usize> = None;
        for (i, c) in result.iter().enumerate() {
            if inside(&c.sketch.outer, &pt)? {
                if let Some(k) = owner {
                    let p = affine(&c.sketch.outer.spans[0].controls[0]);
                    if !inside(&result[k].sketch.outer, &p)? {
                        continue;
                    }
                }
                owner = Some(i);
            }
        }
        let c = &mut result[owner.ok_or("unowned cavity")?];
        c.sketch.operations.push(Operation {
            operation_id: hole.recipe_id.clone(),
            contour: hole,
            add: false,
            z: [Q::zero(), c.sketch.height.clone()],
        });
    }
    for c in &result {
        curved_skeleton::certify_separation(c.sketch.clone())?;
    }
    Ok(result)
}

pub(super) fn assemble(input: Sketch) -> Result<Plan> {
    let mut loops: Vec<_> = std::iter::once(input.outer.clone())
        .chain(input.operations.iter().map(|o| o.contour.clone()))
        .collect();
    for outline in &mut loops {
        if !orientation(&input, outline)? {
            outline.spans.reverse();
            for s in &mut outline.spans {
                reverse(s)
            }
        }
        for s in &mut outline.spans {
            s.controls = bezier::remove_common_factor(&s.controls);
            if s.controls.len() < 2 || s.controls.iter().any(|h| !h[2].is_positive()) {
                return Err("invalid primitive".into());
            }
        }
    }
    let marks = split_marks(&input, &loops)?;
    let (groups, shared) = boundaries(&input, &loops, marks)?;
    let mut columns = vec![];
    for (key, edges) in groups {
        columns.extend(cells(&input, key, edges)?)
    }
    if columns.is_empty() {
        return Err("empty solid".into());
    }
    Ok((columns, shared))
}
