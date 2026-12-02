use super::*;
use std::collections::BTreeSet;

pub const MAX_FAN_QUADS: usize = 64;
const MAX_DYADIC_LEVELS: usize = 64;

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

struct CollarGeometry {
    split: usize,
    inner: [Point; 5],
    cuts: Vec<Point>,
}

fn collar_geometry(fan: &[Quad], clearance_fraction: &Q) -> Result<CollarGeometry> {
    let e = &fan[0][0];
    let mut rays = Vec::new();
    for q in fan {
        rays.push(planar::sub(&q[1], e));
        rays.push(planar::sub(&q[2], e));
    }
    rays.push(planar::sub(&fan.last().unwrap()[3], e));
    let (r0, s0, slast, rq) = (
        &rays[0],
        &rays[1],
        &rays[rays.len() - 2],
        rays.last().unwrap(),
    );
    let feasible: Vec<_> = (2..rays.len() - 2)
        .filter(|&i| {
            let y = &rays[i];
            [
                planar::cross2(r0, y),
                planar::cross2(y, rq),
                planar::cross2(s0, y),
                planar::cross2(y, slast),
            ]
            .iter()
            .all(|d| d > &Q::zero())
        })
        .collect();
    let split = *feasible
        .get(feasible.len() / 2)
        .ok_or(TemplateError::NoExistingDividingRay)?;
    let y = &rays[split];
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
    Ok(CollarGeometry { split, inner, cuts })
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
            owners(geometry.split..2 * fan.len()),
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
    let geometry = collar_geometry(fan, clearance_fraction)?;
    let locations = locate_cuts(&geometry)?;
    for level in 1..=MAX_DYADIC_LEVELS {
        let Some(cuts) = dyadic_cuts(&geometry.inner, &locations, level) else {
            continue;
        };
        match candidate(fan, &geometry, &cuts, protected) {
            Ok(section) => return Ok(section),
            Err(TemplateError::NonConvexCandidate { .. }) => continue,
            Err(error) => return Err(error),
        }
    }
    Err(TemplateError::BudgetExceeded)
}
