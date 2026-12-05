use super::*;
use std::collections::{BTreeMap, BTreeSet};

pub const MAX_FAN_QUADS: usize = 64;
const MAX_DYADIC_LEVELS: usize = 64;
/// Certificate method of a collar whose dividing ray is new: the checks are
/// the same; the name records that no source ray divides the fan.
const INSERTED_RAY_METHOD: &str = "new dividing ray with one moved internal junction; strict bilinear corner determinants, exact oriented boundary chain, simple source boundary of degree one";
/// Dyadic levels tried per geometry with a new dividing ray.
const NEW_RAY_DYADIC_LEVELS: usize = 16;

fn validate_fan(fan: &[Quad]) -> Result<()> {
    if fan.len() < 2 {
        return Err(TemplateError::InvalidFan);
    }
    if fan.len() > MAX_FAN_QUADS {
        return Err(TemplateError::BudgetExceeded);
    }
    certificate::strict_sources(fan)?;
    let e = &fan[0][0];
    if fan.iter().any(|q| &q[0] != e)
        || fan.windows(2).any(|p| p[0][3] != p[1][1])
        || fan[0][1] == fan.last().unwrap()[3]
    {
        return Err(TemplateError::InvalidFan);
    }
    Ok(())
}

fn ray_hit(ray: &Point, polyline: &[Point]) -> Result<Q> {
    let mut hits = BTreeSet::new();
    for edge in polyline.windows(2) {
        let v = planar::sub(&edge[1], &edge[0]);
        let determinant = planar::cross2(ray, &v);
        if determinant.is_zero() {
            continue;
        }
        let t = planar::cross2(&edge[0], &v) / &determinant;
        let s = planar::cross2(&edge[0], ray) / &determinant;
        if t > Q::zero() && s >= Q::zero() && s <= Q::one() {
            hits.insert(t);
        }
    }
    if hits.len() != 1 {
        return Err(TemplateError::AmbiguousRayIntersection);
    }
    Ok(hits.into_iter().next().unwrap())
}

#[derive(Clone)]
struct CollarGeometry {
    split: usize,
    inner: [Point; 5],
    cuts: Vec<Point>,
    /// Ray index `m` when the dividing ray is new and lies strictly between
    /// rays `m` and `m + 1`; `None` when it is the existing ray `split`.
    inserted: Option<usize>,
}

/// Strict conditions on a dividing direction: both folded cells convex at E
/// and the direction strictly between the far corners of the end quads.
fn dividing(y: &Point, r0: &Point, s0: &Point, slast: &Point, rq: &Point) -> bool {
    [
        planar::cross2(r0, y),
        planar::cross2(y, rq),
        planar::cross2(s0, y),
        planar::cross2(y, slast),
    ]
    .iter()
    .all(|d| d > &Q::zero())
}

/// New dividing rays when no existing fan ray qualifies, which happens on
/// reentrant fans wider than a half turn. The feasible set is an open cone
/// bounded by some of the directions `±r0, ±s0, ±slast, ±rq`; dyadic convex
/// combinations of two of them that satisfy the strict conditions lie inside
/// it. Each ray ends on the fan's outer boundary, inside the source material.
/// Candidates are ordered by decreasing length, then by generation order.
fn new_dividing_rays(rays: &[Point]) -> Vec<(usize, Point)> {
    const CANDIDATES: usize = 6;
    let (r0, s0, slast, rq) = (
        &rays[0],
        &rays[1],
        &rays[rays.len() - 2],
        rays.last().unwrap(),
    );
    let neg = |v: &Point| -> Point { std::array::from_fn(|a| -&v[a]) };
    let edges = [
        r0.clone(),
        neg(r0),
        s0.clone(),
        neg(s0),
        slast.clone(),
        neg(slast),
        rq.clone(),
        neg(rq),
    ];
    let mut found: Vec<(usize, Point)> = Vec::new();
    for (i, a) in edges.iter().enumerate() {
        for b in &edges[i + 1..] {
            for w in 1..8 {
                let w = Q::new(w.into(), 8.into());
                let direction: Point =
                    std::array::from_fn(|k| (Q::one() - &w) * &a[k] + &w * &b[k]);
                if !dividing(&direction, r0, s0, slast, rq)
                    || found.iter().any(|(_, y)| {
                        planar::cross2(y, &direction).is_zero()
                            && y[0].clone() * &direction[0] + &y[1] * &direction[1] > Q::zero()
                    })
                {
                    continue;
                }
                let Some(m) = (0..rays.len() - 1).find(|&m| {
                    planar::cross2(&rays[m], &direction) > Q::zero()
                        && planar::cross2(&direction, &rays[m + 1]) > Q::zero()
                }) else {
                    continue;
                };
                let Ok(t) = ray_hit(&direction, &rays[m..=m + 1]) else {
                    continue;
                };
                found.push((m, std::array::from_fn(|k| &t * &direction[k])));
            }
        }
    }
    let length = |y: &Point| &y[0] * &y[0] + &y[1] * &y[1];
    found.sort_by(|a, b| length(&b.1).cmp(&length(&a.1)));
    found.truncate(CANDIDATES);
    found
}

/// All collar geometries to try, in order. An existing dividing ray keeps the
/// historical single geometry; otherwise each new dividing ray gives one.
fn collar_geometries(fan: &[Quad], clearance_fraction: &Q) -> Result<Vec<CollarGeometry>> {
    let e = &fan[0][0];
    let rays = fan_rays(fan);
    let feasible: Vec<_> = (2..rays.len() - 2)
        .filter(|&i| {
            dividing(
                &rays[i],
                &rays[0],
                &rays[1],
                &rays[rays.len() - 2],
                &rays[rays.len() - 1],
            )
        })
        .collect();
    if let Some(&split) = feasible.get(feasible.len() / 2) {
        let y = rays[split].clone();
        return Ok(vec![collar_geometry(
            e,
            &rays,
            split,
            None,
            &y,
            clearance_fraction,
        )?]);
    }
    let mut geometries = Vec::new();
    for (m, y) in new_dividing_rays(&rays) {
        // Residual cells index rays in pairs; m + 1 is the first ray after
        // the new one, so the folded owner split stays consistent.
        if let Ok(g) = collar_geometry(e, &rays, m + 1, Some(m), &y, clearance_fraction) {
            geometries.push(g);
        }
    }
    if geometries.is_empty() {
        return Err(TemplateError::NoExistingDividingRay);
    }
    Ok(geometries)
}

fn collar_geometry(
    e: &Point,
    rays: &[Point],
    split: usize,
    inserted: Option<usize>,
    y: &Point,
    clearance_fraction: &Q,
) -> Result<CollarGeometry> {
    let (r0, s0, slast, rq) = (
        &rays[0],
        &rays[1],
        &rays[rays.len() - 2],
        rays.last().unwrap(),
    );
    // Integer outward factors retain k*D-C >= D > 0 while avoiding a
    // needless denominator in every point of the prepared collar.
    let k = Q::one()
        + (planar::cross2(r0, y) / (planar::cross2(s0, y) + planar::cross2(r0, s0))).ceil();
    let kp = Q::one()
        + (planar::cross2(y, rq) / (planar::cross2(slast, rq) + planar::cross2(y, slast))).ceil();
    let scale = |v: &Point, factor: &Q| std::array::from_fn(|a| &v[a] * factor);
    let inner = [
        r0.clone(),
        scale(s0, &k),
        y.clone(),
        scale(slast, &kp),
        rq.clone(),
    ];
    let hits = rays
        .iter()
        .map(|ray| ray_hit(ray, &inner))
        .collect::<Result<Vec<_>>>()?;
    // Each scaled ray hit remains <= clearance_fraction. Rounding this
    // positive dimensionless bound upward is exact, with no geometric fit.
    let lambda = clearance_fraction / hits.iter().max().ok_or(TemplateError::InvalidFan)?.ceil();
    let lift = |v: &Point| std::array::from_fn(|a| &e[a] + &lambda * &v[a]);
    let inner = inner.each_ref().map(lift);
    let cuts: Vec<_> = rays
        .iter()
        .zip(hits)
        .map(|(ray, t)| lift(&scale(ray, &t)))
        .collect();
    Ok(CollarGeometry {
        split,
        inner,
        cuts,
        inserted,
    })
}

enum CutLocation {
    Fixed(usize),
    Segment(usize, Q),
}

fn locate_cuts(geometry: &CollarGeometry) -> Result<Vec<CutLocation>> {
    geometry
        .cuts
        .iter()
        .map(|point| {
            if let Some(i) = geometry.inner.iter().position(|p| p == point) {
                return Ok(CutLocation::Fixed(i));
            }
            let pieces = geometry
                .inner
                .windows(2)
                .enumerate()
                .filter(|(_, pair)| planar::on_segment(&pair[0], &pair[1], point))
                .collect::<Vec<_>>();
            let [(piece, pair)] = pieces.as_slice() else {
                return Err(TemplateError::AmbiguousRayIntersection);
            };
            let axis = (0..2)
                .find(|&a| pair[0][a] != pair[1][a])
                .ok_or(TemplateError::CoverageMismatch)?;
            let parameter = (&point[axis] - &pair[0][axis]) / (&pair[1][axis] - &pair[0][axis]);
            Ok(CutLocation::Segment(*piece, parameter))
        })
        .collect()
}

fn dyadic_cuts(inner: &[Point; 5], locations: &[CutLocation], level: usize) -> Option<Vec<Point>> {
    let denominator = num_bigint::BigInt::one() << level;
    let scale = Q::from_integer(denominator.clone());
    let half = Q::new(1.into(), 2.into());
    let mut previous = None;
    let mut cuts = Vec::new();
    for location in locations {
        let (key, point) = match location {
            CutLocation::Fixed(i) => (Q::from_integer((*i).into()), inner[*i].clone()),
            CutLocation::Segment(i, t) => {
                let rounded = (t * &scale + &half).floor().to_integer();
                let parameter = Q::new(rounded, denominator.clone());
                let point = std::array::from_fn(|a| {
                    &inner[*i][a] + &parameter * (&inner[i + 1][a] - &inner[*i][a])
                });
                (Q::from_integer((*i).into()) + parameter, point)
            }
        };
        if previous.as_ref().is_some_and(|value| &key <= value) {
            return None;
        }
        previous = Some(key);
        cuts.push(point);
    }
    Some(cuts)
}

/// With a new dividing ray between rays `m` and `m + 1`, the internal
/// junction of one of these rays moves onto the new inner vertex Y: the
/// residual edge then runs from Y to the unchanged outer vertex of that ray.
/// No source edge, outer vertex or material boundary changes. The cuts of
/// the end rays and of the rays through Z and Z' stay fixed because they are
/// vertices of the inner polyline.
fn junction_variants(geometry: &CollarGeometry, cuts: Vec<Point>) -> Vec<Vec<Point>> {
    let Some(m) = geometry.inserted else {
        return vec![cuts];
    };
    let last = cuts.len() - 2;
    [m + 1, m]
        .into_iter()
        .filter(|&j| j > 1 && j < last)
        .map(|j| {
            let mut moved = cuts.clone();
            moved[j] = geometry.inner[2].clone();
            moved
        })
        .collect()
}

fn candidate(
    fan: &[Quad],
    geometry: &CollarGeometry,
    cuts: &[Point],
    protected: &[Point],
) -> Result<PreparedSection> {
    let e = &fan[0][0];
    let [a, z, y, zp, b] = geometry.inner.clone();
    let owners = |range: std::ops::Range<usize>| {
        range
            .map(|half| half / 2)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    };
    let mut cells = vec![
        cell(
            [e.clone(), a.clone(), z.clone(), y.clone()],
            owners(0..geometry.split),
            CellRole::Folded,
        ),
        cell(
            [e.clone(), y.clone(), zp.clone(), b.clone()],
            owners(geometry.inserted.unwrap_or(geometry.split)..2 * fan.len()),
            CellRole::Folded,
        ),
    ];
    for (i, q) in fan.iter().enumerate() {
        let (ai, bi, aj) = (&cuts[2 * i], &cuts[2 * i + 1], &cuts[2 * i + 2]);
        // Moving an internal junction can cross an old cell boundary. This
        // is conservative construction provenance, not a cellwise coverage
        // assertion. The body assembler independently checks exterior lineage.
        let provenance = |first: usize, second: usize| {
            if cuts[first] == geometry.cuts[first] && cuts[second] == geometry.cuts[second] {
                vec![i]
            } else {
                (0..fan.len()).collect()
            }
        };
        cells.push(cell(
            [ai.clone(), q[1].clone(), q[2].clone(), bi.clone()],
            provenance(2 * i, 2 * i + 1),
            CellRole::Residual,
        ));
        cells.push(cell(
            [bi.clone(), q[2].clone(), q[3].clone(), aj.clone()],
            provenance(2 * i + 1, 2 * i + 2),
            CellRole::Residual,
        ));
    }
    let fold = FoldPair {
        cells: [0, 1],
        corner: e.clone(),
        source_corner: None,
        outer: [a, e.clone(), b],
        inner: [z, y, zp],
    };
    finish(fan, cells, vec![fold], protected)
}

/// Prepare an already ordered open fan Qi=[E,Ri,Si,R(i+1)]. The positive
/// clearance fraction is relative to the computed ray bound. Only internal
/// junctions on the fixed collar segments move to dyadic parameters; the
/// material boundary and folded-pair vertices remain exact and unchanged.
pub fn prepare_collar(
    fan: &[Quad],
    clearance_fraction: &Q,
    protected: &[Point],
) -> Result<PreparedSection> {
    if clearance_fraction <= &Q::zero() || clearance_fraction >= &Q::one() {
        return Err(TemplateError::InvalidParameter);
    }
    validate_fan(fan)?;
    // A failure of a ray-based geometry is not final: the free collar below
    // is the general fallback. The first typed error of this stage is
    // reported if the fallback also fails.
    let mut first_error = None;
    match collar_geometries(fan, clearance_fraction) {
        Ok(geometries) => {
            for geometry in geometries {
                match dyadic_candidate(fan, &geometry, protected) {
                    Ok(Some(section)) => return Ok(section),
                    Ok(None) => {}
                    Err(error) => {
                        first_error.get_or_insert(error);
                    }
                }
            }
        }
        Err(error) => first_error = Some(error),
    }
    let rays = fan_rays(fan);
    let last = rays.len() - 1;
    let mut directions: Vec<Point> = (2..last - 1)
        .filter(|&i| dividing(&rays[i], &rays[0], &rays[1], &rays[last - 1], &rays[last]))
        .map(|i| rays[i].clone())
        .collect();
    directions.extend(new_dividing_rays(&rays).into_iter().map(|(_, y)| y));
    let fallback = if directions.is_empty() {
        None
    } else {
        super::free_collar::prepare(fan, &directions, clearance_fraction, protected)?
    };
    fallback.ok_or_else(|| first_error.unwrap_or(TemplateError::BudgetExceeded))
}

/// Counterclockwise boundary of a conforming union of quads, as the vertex
/// cycle that starts at `start`. `None` if the union is not one simple disc
/// with conforming edges.
fn region_boundary(quads: &[Quad], start: &Point) -> Option<Vec<Point>> {
    let mut edges = BTreeMap::<(Point, Point), i32>::new();
    for q in quads {
        for i in 0..4 {
            let (a, b) = (q[i].clone(), q[(i + 1) % 4].clone());
            if let Some(n) = edges.get_mut(&(b.clone(), a.clone())) {
                *n -= 1;
            } else {
                *edges.entry((a, b)).or_default() += 1;
            }
        }
    }
    let mut next = BTreeMap::new();
    for ((a, b), n) in edges {
        match n {
            0 => {}
            1 => {
                if next.insert(a, b).is_some() {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let mut cycle = vec![start.clone()];
    let mut at = next.get(start)?.clone();
    while at != *start {
        if cycle.len() > next.len() {
            return None;
        }
        cycle.push(at.clone());
        at = next.get(&at)?.clone();
    }
    (cycle.len() == next.len()).then_some(cycle)
}

/// Free collar on a fan prolonged along its two straight boundary rays by
/// `extension` quads (cells met at non-design junctions on those rays). The
/// fold takes a fraction of the prolonged rays; the junctions lying on the
/// rays disappear; the outer boundary of the union is unchanged and the
/// unchanged template certificate decides.
pub fn prepare_extended_collar(
    fan: &[Quad],
    extension: &[Quad],
    clearance_fraction: &Q,
    protected: &[Point],
) -> Result<PreparedSection> {
    if fan.is_empty() || fan.len() > MAX_FAN_QUADS {
        return Err(TemplateError::InvalidFan);
    }
    if clearance_fraction <= &Q::zero() || clearance_fraction >= &Q::one() {
        return Err(TemplateError::InvalidParameter);
    }
    let region: Vec<Quad> = fan.iter().chain(extension).cloned().collect();
    certificate::strict_sources(&region)?;
    let e = fan[0][0].clone();
    let cycle = region_boundary(&region, &e).ok_or(TemplateError::NonSimpleBoundary)?;
    // cycle = [E, (junctions on ray 1), F1, ..., F2, (junctions on ray 2)]
    let on_ray = |p: &Point, ray: &Point| {
        let v = planar::sub(p, &e);
        planar::cross2(&v, ray).is_zero() && v[0].clone() * &ray[0] + &v[1] * &ray[1] > Q::zero()
    };
    let first = planar::sub(&cycle[1], &e);
    let last = planar::sub(cycle.last().unwrap(), &e);
    let mut lo = 1;
    while lo + 1 < cycle.len() && on_ray(&cycle[lo + 1], &first) {
        lo += 1;
    }
    let mut hi = cycle.len() - 1;
    while hi > lo + 1 && on_ray(&cycle[hi - 1], &last) {
        hi -= 1;
    }
    let outer = cycle[lo..=hi].to_vec();
    let (ray_first, ray_last) = (
        planar::sub(&outer[0], &e),
        planar::sub(&outer[outer.len() - 1], &e),
    );
    let rays = fan_rays(fan);
    let inside = |y: &Point| {
        planar::cross2(&ray_first, y) > Q::zero() && planar::cross2(y, &ray_last) > Q::zero()
    };
    // The sum of the two prolonged rays first: it is the bisector when the
    // rays have equal lengths, which gives a symmetric fold for the treatment
    // profile; then the existing and new dividing rays.
    let sum: Point = std::array::from_fn(|k| &ray_first[k] + &ray_last[k]);
    let mut directions: Vec<Point> = Vec::new();
    if inside(&sum) {
        directions.push(sum);
    }
    directions.extend(
        rays[1..rays.len() - 1]
            .iter()
            .filter(|y| inside(y))
            .cloned(),
    );
    if rays.len() >= 5 {
        directions.extend(new_dividing_rays(&rays).into_iter().map(|(_, y)| y));
    }
    if directions.is_empty() {
        return Err(TemplateError::NoExistingDividingRay);
    }
    super::free_collar::prepare_region(
        &region,
        &e,
        &outer,
        &directions,
        clearance_fraction,
        protected,
    )?
    .ok_or(TemplateError::BudgetExceeded)
}

/// Rays from the corner E to the outer fan vertices `R0, S0, R1, ..., Rq`.
fn fan_rays(fan: &[Quad]) -> Vec<Point> {
    let e = &fan[0][0];
    let mut rays = Vec::new();
    for q in fan {
        rays.push(planar::sub(&q[1], e));
        rays.push(planar::sub(&q[2], e));
    }
    rays.push(planar::sub(&fan.last().unwrap()[3], e));
    rays
}

fn dyadic_candidate(
    fan: &[Quad],
    geometry: &CollarGeometry,
    protected: &[Point],
) -> Result<Option<PreparedSection>> {
    let geometry = geometry.clone();
    let locations = locate_cuts(&geometry)?;
    let levels = if geometry.inserted.is_some() {
        NEW_RAY_DYADIC_LEVELS
    } else {
        MAX_DYADIC_LEVELS
    };
    for level in 1..=levels {
        let Some(cuts) = dyadic_cuts(&geometry.inner, &locations, level) else {
            continue;
        };
        for cuts in junction_variants(&geometry, cuts) {
            match candidate(fan, &geometry, &cuts, protected) {
                Ok(mut section) => {
                    if geometry.inserted.is_some() {
                        section.certificate.method = INSERTED_RAY_METHOD;
                    }
                    return Ok(Some(section));
                }
                Err(TemplateError::NonConvexCandidate { .. }) => continue,
                Err(error) => return Err(error),
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod wide_reentrant_fan_tests {
    use super::*;

    fn p(x: i64, y: i64, d: i64) -> Point {
        [Q::new(x.into(), d.into()), Q::new(y.into(), d.into())]
    }

    fn fan(rays: &[Point]) -> Vec<Quad> {
        let e = p(0, 0, 1);
        (0..rays.len() / 2)
            .map(|i| {
                [
                    e.clone(),
                    rays[2 * i].clone(),
                    rays[2 * i + 1].clone(),
                    rays[2 * i + 2].clone(),
                ]
            })
            .collect()
    }

    /// A fan observed at a reentrant hole corner of a generated planner body.
    /// No existing ray divides it into two convex folded cells.
    fn wide_fans() -> Vec<Vec<Quad>> {
        vec![fan(&[
            p(1, 0, 1),
            p(0, 1, 1),
            p(-2, 3, 2),
            p(-375, -417, 1000),
            p(438, -2125, 1000),
            p(958, -1917, 1000),
            p(4, -3, 4),
        ])]
    }

    /// A planner cell with a nearly flat angle at the corner and an outer
    /// edge passing close to it. The ray-based collar has no candidate; the
    /// free collar finds one (the external audit of 2026-12-04 gave a
    /// hand-written seven-cell witness for this exact input). Outer vertices
    /// stay vertices, the area is preserved and the method is recorded.
    #[test]
    fn nearly_flat_corner_cell_uses_the_free_collar() {
        let source = fan(&[
            p(1, 0, 1),
            p(0, 1, 1),
            p(-2, 3, 2),
            p(8, -19, 13),
            p(25, -48, 13),
            [
                Q::new(434.into(), 39.into()),
                Q::new((-128).into(), 13.into()),
            ],
            p(192, -144, 13),
        ]);
        let section = prepare_collar(&source, &Q::new(1.into(), 2.into()), &[]).unwrap();
        assert_eq!(
            section.certificate.method,
            super::super::free_collar::FREE_COLLAR_METHOD
        );
        assert_eq!(
            section.certificate.source_area,
            section.certificate.result_area
        );
        let e = &source[0][0];
        assert_eq!(
            section.cells.iter().filter(|c| c.quad.contains(e)).count(),
            2
        );
        for q in &source {
            for v in &q[1..] {
                assert!(section.cells.iter().any(|c| c.quad.contains(v)));
            }
        }
        // The requested clearance bounds the allocation actually chosen, which
        // the certificate reports (external review, 2026-12-04).
        for clearance in [Q::new(1.into(), 2.into()), Q::new(1.into(), 1000.into())] {
            let section = prepare_collar(&source, &clearance, &[]).unwrap();
            let scale = section.certificate.fold_scale.clone().unwrap();
            assert!(scale > Q::zero() && scale <= clearance);
            let fold = &section.folds[0];
            let a = &fold.outer[0];
            let expected: Point =
                std::array::from_fn(|k| &e[k] + &scale * (&source[0][1][k] - &e[k]));
            assert_eq!(*a, expected);
        }
    }

    #[test]
    fn wide_reentrant_fans_get_a_new_dividing_ray() {
        for source in wide_fans() {
            let rays: Vec<Point> = source
                .iter()
                .flat_map(|q| [q[1].clone(), q[2].clone()])
                .collect();
            assert!((2..rays.len() - 1).all(|i| !dividing(
                &rays[i],
                &rays[0],
                &rays[1],
                &rays[rays.len() - 1],
                &source.last().unwrap()[3]
            )));
            let section = prepare_collar(&source, &Q::new(1.into(), 2.into()), &[]).unwrap();
            assert_eq!(
                section.certificate.source_area,
                section.certificate.result_area
            );
            assert_eq!(section.folds.len(), 1);
            assert_eq!(section.certificate.method, INSERTED_RAY_METHOD);
            let e = &source[0][0];
            assert_eq!(
                section.cells.iter().filter(|c| c.quad.contains(e)).count(),
                2
            );
            // Outer vertices and edges are unchanged: every source outer
            // vertex is still a cell vertex and no cell vertex is new on an
            // outer source edge.
            for q in &source {
                for v in &q[1..] {
                    assert!(section.cells.iter().any(|c| c.quad.contains(v)));
                }
            }
        }
    }
}
