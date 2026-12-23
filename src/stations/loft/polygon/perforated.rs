//! Through cuts on a moving polygon. A temporary bridge is traversed twice,
//! never labelled as a wall. It is an interface, not a cut in the solid.
use super::*;
use crate::exact::{
    planar::{dot, sub},
    sweep,
};
mod bridge;
mod strip;

type Rows = Vec<Ring>;

fn parse(level: &Level) -> Result<(Ring, Vec<Outline>)> {
    if level.shift != 0 {
        return Err("perforated loft requires unshifted contours".into());
    }
    let sketch = curved_skeleton::separated_section(&level.section)?;
    let Outline::Linear(outer) = Outline::contour(&sketch.outer, level.section.field("outer")?, 0)?
    else {
        return Err("moving plate requires a polygon outline".into());
    };
    let mut holes = Vec::new();
    let ops = level.section.field("operations")?.items()?;
    let mut ids = std::collections::BTreeSet::new();
    for (op, recipe) in sketch.operations.iter().zip(ops) {
        if op.add || !op.z[0].is_zero() || op.z[1] != sketch.height {
            return Err("loft requires through openings".into());
        }
        holes.push(Outline::contour(&op.contour, recipe, 0)?);
    }
    for l in std::iter::once(&sketch.outer).chain(sketch.operations.iter().map(|op| &op.contour)) {
        let local = l
            .spans
            .iter()
            .map(|s| &s.entity_id)
            .collect::<std::collections::BTreeSet<_>>();
        if local.into_iter().any(|s| s.contains('/') || !ids.insert(s)) {
            return Err("ambiguous loft wall identity".into());
        }
    }
    Ok((outer, holes))
}

// A single round hole needs no extra straight cage. Split the exact circle
// at rational rays from its centre, fixed at every level. The rays retain
// their cyclic order by strict visibility and the minor-arc test.
fn tube(rows: &[Ring], holes: &[Profile]) -> Result<Vec<Chart>> {
    let centres = holes.iter().map(Profile::centre).collect::<Vec<_>>();
    if rows[0].points.contains(&centres[0]) {
        return Err("bore centre lies on boundary".into());
    }
    let rays = round::directions(&rows[0], &centres[0]);
    let mut charts = Vec::new();
    for i in 0..rays.len() {
        let j = (i + 1) % rays.len();
        let rays_at = |k: usize| [&rows[k].points[i], &rows[k].points[j], &centres[k]];
        if !(1..rows.len()).all(|k| moving::left(rays_at(k - 1), rays_at(k))) {
            return Err("unproved visibility from moving bore".into());
        }
        let unit = round::arc(&rays[i], &rays[j])?;
        let mut planes = Vec::new();
        for (outer, hole) in rows.iter().zip(holes) {
            let c = hole.centre();
            let radius = &hole.bounds[1][0] - &c[0];
            let mut plane: Vec<_> = unit
                .iter()
                .map(|[x, y, w]| [x * &radius + w * &c[0], y * &radius + w * &c[1], w.clone()])
                .collect();
            plane.extend(sweep::aligned_line(
                &unit,
                &outer.points[i],
                &outer.points[j],
            )?);
            planes.push(plane);
        }
        let mut edges = vec![(0, false, holes.iter().map(|h| h.ids[0].clone()).collect())];
        if !rows[0].labels[i].is_empty() {
            edges.push((0, true, rows.iter().map(|r| r.labels[i].clone()).collect()));
        }
        charts.push(Chart { planes, edges });
    }
    Ok(charts)
}

// Surround a circle by an affine square, not a polygonal approximation.
// Its four sides cancel against the straight dissection. Only the exact
// inner circle owns a design label. Existing rail code fixes the gauge.
fn cage(holes: &[Profile], maps: &mut Vec<Chart>) -> Result<Rows> {
    let mut boxes = holes.to_vec();
    for b in &mut boxes {
        b.round = false;
        let c = b.centre();
        for p in &mut b.bounds {
            for k in 0..2 {
                p[k] = &p[k] + (&p[k] - &c[k]) / n(2);
            }
        }
    }
    for mut map in collar(holes, &boxes, &boxes[0], true, false)? {
        map.edges.retain(|(_, upper, _)| !upper);
        maps.push(map);
    }
    Ok(boxes
        .iter()
        .map(|b| Ring {
            points: (0..4).map(|i| b.corner(i)).collect(),
            labels: vec![String::new(); 4],
        })
        .collect())
}

// Each contour is simple. A first contact between two moving polygon
// boundaries must place a vertex of one on a side of the other.
fn apart(a: &[Ring], b: &[Ring]) -> bool {
    (0..a[0].points.len()).all(|i| {
        let j = (i + 1) % a[0].points.len();
        (0..b[0].points.len()).all(|k| {
            let triple = |h: usize| [&a[h].points[i], &a[h].points[j], &b[h].points[k]];
            (1..a.len()).all(|h| moving::clear(triple(h - 1), triple(h), BISECTIONS))
        })
    })
}

pub(super) fn charts(levels: &[Level]) -> Result<Vec<Chart>> {
    let (outer, holes): (Rows, Vec<_>) = levels
        .iter()
        .map(parse)
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .unzip();
    simple(&outer)?;
    let count = holes[0].len();
    if count == 0 || holes.iter().any(|v| v.len() != count) {
        return Err("loft contour count changed".into());
    }
    let mut budget = spline::MAX_CONTROLS;
    if count > 1 {
        if let Some(maps) = strip::plan(&outer, &holes, &mut budget) {
            return Ok(maps);
        }
    }
    let mut maps = vec![];
    let mut rings: Vec<Rows> = vec![];
    for i in 0..count {
        let mut poly = vec![];
        let mut round = vec![];
        for row in &holes {
            match &row[i] {
                Outline::Circle(p) => round.push(p.clone()),
                Outline::Linear(r) => poly.push(r.clone()),
            }
        }
        if !round.is_empty() {
            if !poly.is_empty() {
                return Err("opening contour type changed".into());
            }
            if count == 1 {
                return tube(&outer, &round);
            }
            poly = cage(&round, &mut maps)?;
        }
        simple(&poly)?;
        for rows in std::iter::once(&outer).chain(&rings) {
            if !apart(&poly, rows) || !apart(rows, &poly) {
                return Err("moving loft openings not separated".into());
            }
        }
        rings.push(poly);
    }
    maps.extend(bridge::plan(outer, &rings, budget)?);
    Ok(maps)
}
