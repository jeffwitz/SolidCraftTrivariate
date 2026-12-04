use super::*;
use std::collections::{BTreeMap, BTreeSet};

type Boundary = BTreeMap<(Point, Point), i32>;

pub(super) fn strict_sources(source: &[Quad]) -> Result<()> {
    for (cell, q) in source.iter().enumerate() {
        if planar::quad_determinants(q).iter().any(|d| d <= &Q::zero()) {
            return Err(TemplateError::NonConvexSource { cell });
        }
    }
    Ok(())
}

fn boundary<'a>(
    quads: impl IntoIterator<Item = &'a Quad>,
    vertices: &BTreeSet<Point>,
) -> Result<Boundary> {
    let mut result = Boundary::new();
    for q in quads {
        for i in 0..4 {
            let (a, b) = (&q[i], &q[(i + 1) % 4]);
            let d = planar::sub(b, a);
            let axis = (0..2)
                .find(|&j| !d[j].is_zero())
                .ok_or(TemplateError::CoverageMismatch)?;
            let mut cuts: Vec<_> = vertices
                .iter()
                .filter(|p| planar::on_segment(a, b, p))
                .map(|p| ((&p[axis] - &a[axis]) / &d[axis], p))
                .collect();
            cuts.sort_by(|a, b| a.0.cmp(&b.0));
            for pair in cuts.windows(2) {
                let (p, r) = (pair[0].1, pair[1].1);
                let (key, sign) = if p < r {
                    ((p.clone(), r.clone()), 1)
                } else {
                    ((r.clone(), p.clone()), -1)
                };
                *result.entry(key).or_default() += sign;
            }
        }
    }
    result.retain(|_, n| *n != 0);
    Ok(result)
}

fn simple_boundary(boundary: &Boundary) -> Result<()> {
    let mut next = BTreeMap::new();
    let mut incoming = BTreeSet::new();
    for ((a, b), count) in boundary {
        let (a, b) = match count {
            1 => (a, b),
            -1 => (b, a),
            _ => return Err(TemplateError::NonSimpleBoundary),
        };
        if next.insert(a.clone(), b.clone()).is_some() || !incoming.insert(b.clone()) {
            return Err(TemplateError::NonSimpleBoundary);
        }
    }
    let start = next
        .keys()
        .next()
        .ok_or(TemplateError::NonSimpleBoundary)?
        .clone();
    let mut polygon = Vec::new();
    let mut current = start.clone();
    loop {
        if polygon.contains(&current) {
            return Err(TemplateError::NonSimpleBoundary);
        }
        polygon.push(current.clone());
        current = next
            .get(&current)
            .ok_or(TemplateError::NonSimpleBoundary)?
            .clone();
        if current == start {
            break;
        }
    }
    if polygon.len() != next.len() || planar::signed_area(&polygon) <= Q::zero() {
        return Err(TemplateError::NonSimpleBoundary);
    }
    for i in 0..polygon.len() {
        for j in i + 1..polygon.len() {
            if j == i + 1 || (i == 0 && j + 1 == polygon.len()) {
                continue;
            }
            if planar::segments_intersect(
                &polygon[i],
                &polygon[(i + 1) % polygon.len()],
                &polygon[j],
                &polygon[(j + 1) % polygon.len()],
            ) {
                return Err(TemplateError::NonSimpleBoundary);
            }
        }
    }
    Ok(())
}

pub(super) fn certify(
    source: &[Quad],
    cells: &[TemplateCell],
    protected: &[Point],
) -> Result<TemplateCertificate> {
    strict_sources(source)?;
    let mut minimum = None::<Q>;
    for (cell, candidate) in cells.iter().enumerate() {
        for d in planar::quad_determinants(&candidate.quad) {
            if d <= Q::zero() {
                return Err(TemplateError::NonConvexCandidate { cell });
            }
            minimum = Some(minimum.map_or(d.clone(), |m| m.min(d)));
        }
    }
    let vertices: BTreeSet<_> = source
        .iter()
        .flat_map(|q| q.iter())
        .chain(cells.iter().flat_map(|c| c.quad.iter()))
        .cloned()
        .collect();
    let original_boundary = boundary(source, &vertices)?;
    simple_boundary(&original_boundary)?;
    if boundary(cells.iter().map(|c| &c.quad), &vertices)? != original_boundary {
        return Err(TemplateError::CoverageMismatch);
    }
    let source_area: Q = source.iter().map(|q| planar::signed_area(q)).sum();
    let result_area: Q = cells.iter().map(|c| planar::signed_area(&c.quad)).sum();
    if source_area != result_area {
        return Err(TemplateError::CoverageMismatch);
    }
    let original_vertices: BTreeSet<_> = source
        .iter()
        .flat_map(|q| q.iter())
        .chain(protected)
        .cloned()
        .collect();
    let mut corner_changes = Vec::new();
    for point in original_vertices {
        let before = source.iter().filter(|q| q.contains(&point)).count();
        let after = cells.iter().filter(|c| c.quad.contains(&point)).count();
        if before != after {
            if protected.contains(&point) {
                return Err(TemplateError::ChangedProtectedCorner {
                    point,
                    before,
                    after,
                });
            }
            corner_changes.push(CornerIncidenceChange {
                point,
                before,
                after,
            });
        }
    }
    Ok(TemplateCertificate {source_area,result_area,minimum_corner_determinant:minimum.ok_or(TemplateError::CoverageMismatch)?,
        boundary_segments:original_boundary.len(),corner_changes,
        method:"strict bilinear corner determinants, exact oriented boundary chain, simple source boundary of degree one",
        fold_scale:None})
}
