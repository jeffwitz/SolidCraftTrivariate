//! Native difference of a through sweep and a transverse blind sweep.
//! The back wall is continuous. Only the front has two depth bands.
//! T junctions terminate both splits at the projection extrema.
use super::*;
use crate::{
    constraint_system::Ratio,
    curved_skeleton::{parse_section, Loop},
    nurbs_body::{assembly::incidence, geometry::pieces},
};
mod graph;
use graph::Branch;
const NO: &str = "lateral_section_no_certified_separator";
struct Sweep {
    contour: String,
    arcs: Vec<Branch>,
    op: String,
    ends: [Q; 2],
}
fn sweep(contour: Loop, op: String, frame: Option<&PocketFrame>) -> Result<Sweep> {
    let name = contour.recipe_id.clone();
    let mut arcs = vec![];
    for s in contour.spans {
        let mut p = vec![];
        for h in &s.controls {
            if h[2] != s.controls[0][2] {
                return Err(NO);
            }
            let a = &h[0] / &h[2];
            let b = &h[1] / &h[2];
            p.push(if let Some(f) = frame {
                let v = [a - &f.origin[0], b - &f.origin[1], Q::zero()];
                [dot3_q(&v, &f.x_axis), dot3_q(&v, &f.normal)]
            } else {
                [a, b]
            });
        }
        arcs.extend(graph::branches(p, s.entity_id)?);
    }
    let ends = limits(arcs.iter().flat_map(|b| b.range.clone()))?;
    Ok(Sweep {
        contour: name,
        arcs,
        op,
        ends,
    })
}
struct Strip<'a> {
    x: Vec<Q>,
    walls: [Vec<(&'a str, Vec<Q>)>; 2],
}
fn strips<'a, const TANGENT: bool, const BALANCED: bool>(
    s: &'a [Sweep; 2],
    bounds: &Bounds,
    floor: &Q,
) -> Result<Vec<Strip<'a>>> {
    let mut events = bounds[0].to_vec();
    for a in s {
        if a.ends[0] <= bounds[0][0] || a.ends[1] >= bounds[0][1] {
            return Err(NO);
        }
        events.extend(a.arcs.iter().flat_map(|b| b.range.clone()));
    }
    events.sort();
    events.dedup();
    let mut out = vec![];
    for w in events.windows(2) {
        let arcs = s.each_ref().map(|a| {
            a.arcs
                .iter()
                .filter(|b| b.range[0] <= w[0] && b.range[1] >= w[1])
                .collect::<Vec<_>>()
        });
        for i in 0..2 {
            let active = s[i].ends[0] <= w[0] && s[i].ends[1] >= w[1];
            if arcs[i].len() != if active { 2 } else { 0 } {
                return Err(NO);
            }
        }
        let pole = [0, 1].map(|i| s.iter().any(|a| a.ends[i] == w[i]));
        let d = (&w[1] - &w[0]) / Q::from_integer(3.into());
        let joints = [0, 1].map(|i| TANGENT && s.iter().any(|a| a.ends.contains(&w[i])));
        let mut r = fit_strip::<BALANCED>(&arcs, w, pole, joints, d)?;
        for (i, pair) in r.walls.iter_mut().enumerate() {
            if pair.is_empty() {
                continue;
            }
            let (lo, hi) = if i == 0 {
                (floor, &bounds[2][1])
            } else {
                (&bounds[1][0], &bounds[1][1])
            };
            if pair[0].1[1] > pair[1].1[1] {
                pair.swap(0, 1)
            }
            for (j, (a, b)) in pair[0].1.iter().zip(&pair[1].1).enumerate() {
                let tip = (j == 0 && s[i].ends[0] == w[0])
                    || (j + 1 == r.x.len() && s[i].ends[1] == w[1]);
                if a <= lo || b >= hi || if tip { a != b } else { a >= b } {
                    return Err(NO);
                }
            }
        }
        out.push(r)
    }
    Ok(out)
}

fn fit_strip<'a, const BALANCED: bool>(
    arcs: &[Vec<&'a Branch>; 2],
    w: &[Q],
    pole: [bool; 2],
    joints: [bool; 2],
    d: Q,
) -> Result<Strip<'a>> {
    let attempt = |divisor: Option<i128>| -> Result<Strip<'a>> {
        let step = if divisor.is_some() {
            crate::tolerance::APPROX
        } else {
            crate::tolerance::QUANTUM
        };
        let delta = Q::new(
            step.numerator.into(),
            (step.denominator * divisor.unwrap_or(1)).into(),
        )
        .min(d.clone());
        // At one turn the endpoint handles must sum to 2L/3 to cancel
        // the cubic coefficient. Both derivatives stay strictly positive.
        let d = if divisor.is_some() && pole[0] != pole[1] {
            &d + &d - &delta
        } else {
            d.clone()
        };
        let x = [
            w[0].clone(),
            &w[0] + if pole[0] { &delta } else { &d },
            &w[1] - if pole[1] { &delta } else { &d },
            w[1].clone(),
        ];
        let mut r = Strip {
            x: vec![],
            walls: arcs
                .each_ref()
                .map(|v| v.iter().map(|b| (b.id.as_str(), vec![])).collect()),
        };
        // Only a foreign turn imposes a short handle on an
        // otherwise regular graph. Pass the event to both adjacent strips.

        refine(arcs, x, &mut r, 0, joints)?;
        Ok(r)
    };
    if BALANCED && pole.contains(&true) {
        for scale in [1, 4, 16, 64] {
            match attempt(Some(scale)) {
                Err("crossing_approximation_budget") => continue,
                outcome => return outcome,
            }
        }
    }
    attempt(None)
}

fn refine(
    arcs: &[Vec<&Branch>; 2],
    x: [Q; 4],
    r: &mut Strip,
    level: usize,
    joints: [bool; 2],
) -> Result<()> {
    if level > 12 || r.x.len() > 768 {
        return Err("crossing_approximation_budget");
    }
    let fit = arcs
        .iter()
        .flatten()
        .map(|b| b.fit(&x, joints))
        .collect::<Result<Vec<_>>>();
    match fit {
        Ok(ys) => {
            let skip = usize::from(!r.x.is_empty());
            r.x.extend(x.into_iter().skip(skip));
            for ((_, row), y) in r.walls.iter_mut().flatten().zip(ys) {
                row.extend(y.into_iter().skip(skip))
            }
            Ok(())
        }
        Err("crossing_refine") => {
            let (l, h) = crate::exact::bezier::split(&x.map(|v| [v]), &Q::new(1.into(), 2.into()));
            for (p, ends) in [(l, [joints[0], false]), (h, [false, joints[1]])] {
                refine(
                    arcs,
                    std::array::from_fn(|i| p[i][0].clone()),
                    r,
                    level + 1,
                    ends,
                )?
            }
            Ok(())
        }
        Err(e) => Err(e),
    }
}

fn parent(out: &mut Vec<NurbsVolume>, deg: [usize; 3], net: Vec<[Q; 4]>) -> Result<()> {
    let shape = [net.len() / ((deg[1] + 1) * 2), deg[1] + 1, 2];
    let mut knots = [vec![], vec![], vec![]];
    for i in 0..3 {
        let n = (shape[i] - 1) / deg[i];
        for j in 0..=n {
            let v = Ratio::new(j as i128, n as i128)?;
            knots[i].extend(vec![v; deg[i] + usize::from(j == 0 || j == n)]);
        }
    }
    let p = NurbsVolume::from_exact(format!("sweep/{}", out.len()), deg, knots, shape, &net)
        .map_err(|_| "crossing_encoding")?;
    out.push(p);
    Ok(())
}

// Close a triangular footprint with a single four-sided chart. Split the
// opposite chord in half, so no tensor face collapses to a point.
fn cap(out: &mut Vec<NurbsVolume>, s: &Strip, j: usize, right: bool, d: [&Q; 2]) -> Result<()> {
    let [a, b] = [0, 1].map(|k| {
        (0..4)
            .map(|i| {
                let n = j + if right { 3 - i } else { i };
                [
                    s.x[n].clone(),
                    s.walls[1][k ^ usize::from(right)].1[n].clone(),
                    Q::one(),
                ]
            })
            .collect::<Vec<_>>()
    });
    let mid = std::array::from_fn(|k| (&a[3][k] + &b[3][k]) / Q::from_integer(2.into()));
    let aa = a[3].clone();
    let bb = b[3].clone();
    let (_, _, p) = crate::curved_skeleton::coons([a, vec![bb, mid.clone()]], [b, vec![aa, mid]])?;
    let net = p
        .iter()
        .flat_map(|h| d.map(|v| [h[0].clone(), h[1].clone(), v.clone(), Q::one()]))
        .collect();
    parent(out, [3, 3, 1], net)?;
    out.last()
        .unwrap()
        .extract_bezier()
        .map_err(|_| "crossing_cap_extract")?[0]
        .map_class()?;
    Ok(())
}

fn fill(out: &mut Vec<NurbsVolume>, s: &Strip, b: &Bounds, f: &Q, band: Option<&Q>) -> Result<()> {
    let last = s.x.len() - 1;
    let [depth, height] = &s.walls;
    let solid = |a: &Q| vec![a.clone(); last + 1];
    let (near, back, low, high, floor) = (
        solid(&b[2][1]),
        solid(&b[2][0]),
        solid(&b[1][0]),
        solid(&b[1][1]),
        solid(f),
    );
    fn intervals<'a>(
        l: &'a Vec<Q>,
        h: &'a Vec<Q>,
        p: &'a [(&str, Vec<Q>)],
    ) -> Vec<(&'a Vec<Q>, &'a Vec<Q>)> {
        if p.is_empty() {
            vec![(l, h)]
        } else {
            vec![(l, &p[0].1), (&p[1].1, h)]
        }
    }
    let mut slab = |i0: usize, i1: usize, z: [&Vec<Q>; 2], d: [&Vec<Q>; 2]| {
        let mut net = vec![];
        for i in i0..=i1 {
            for h in z {
                for t in d {
                    net.push([s.x[i].clone(), h[i].clone(), t[i].clone(), Q::one()])
                }
            }
        }
        parent(out, [3, 1, 1], net)
    };
    for (lo, hi) in intervals(&low, &high, height) {
        slab(0, last, [lo, hi], [&back, &floor])?;
        for (a, c) in intervals(&floor, &near, depth) {
            if let Some(depth) = band.filter(|_| c == &near) {
                let mid = solid(&(&near[0] - depth));
                if a.iter().zip(&mid).any(|(x, y)| x >= y) {
                    return Err("turn_clearance");
                }
                slab(0, last, [lo, hi], [a, &mid])?;
                slab(0, last, [lo, hi], [&mid, c])?;
            } else {
                slab(0, last, [lo, hi], [a, c])?
            }
        }
    }
    if !height.is_empty() {
        let z = [&height[0].1, &height[1].1];
        let l = z[0][0] == z[1][0];
        let r = z[0][last] == z[1][last];
        let i = 3 * usize::from(l);
        let j = last - 3 * usize::from(r);
        if i > j {
            return Err(NO);
        }
        if i < j {
            slab(i, j, z, [&back, &floor])?
        }
        if l {
            cap(out, s, 0, false, [&b[2][0], f])?
        }
        if r {
            cap(out, s, last - 3, true, [&b[2][0], f])?
        }
    }
    Ok(())
}
fn assemble<const TANGENT: bool, const BALANCED: bool>(
    stock: &NurbsBody,
    b: &Bounds,
    s: &[Sweep; 2],
    floor: &Q,
    band: Option<&Q>,
) -> Result<NurbsBody> {
    let mut parents = vec![];
    let mut owners = std::collections::BTreeMap::new();
    let rows = strips::<TANGENT, BALANCED>(s, b, floor)?;
    for r in &rows {
        let n = parents.len();
        fill(&mut parents, r, b, floor, band)?;
        for p in &parents[n..] {
            owners.insert(p.id.clone(), r);
        }
    }
    let faces = parents
        .iter()
        .map(pieces)
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let interfaces = incidence(&parents, &faces)?;
    let mut body = NurbsBody {
        parents,
        interfaces,
        boundary_regions: vec![],
        embedded_edges: vec![],
    };
    for f in faces {
        let region = f.region;
        if body
            .interfaces
            .iter()
            .flat_map(|i| [&i.first, &i.second])
            .any(|v| crate::nurbs_body::geometry::contains(&region, v))
        {
            continue;
        }
        let mut r = DesignBoundaryRegion {
            region,
            feature: String::new(),
            lineage: object([]),
            metadata: object([]),
        };
        let p = body.parent(&r.region.parent_id)?;
        let plane = |k: usize, h: &Q| f.corners.iter().all(|v| v[k] == *h);
        if let Some((k, h)) = b
            .iter()
            .enumerate()
            .find_map(|(k, ends)| ends.iter().find(|h| plane(k, h)).map(|h| (k, h)))
        {
            let old = stock
                .boundary_regions
                .iter()
                .find(|v| on_plane(&stock.parents[0], v, k, h))
                .ok_or(NO)?;
            r.feature = old.feature.clone();
            r.lineage = old.lineage.clone();
            r.metadata = old.metadata.clone();
            if let Json::Object(fields) = &mut r.metadata {
                fields.remove("source_domain");
                fields.remove("source_parameter_axis");
            }
        } else {
            let (owner, role, edge) = if plane(2, floor) {
                (&s[1], "pocket_floor", None)
            } else {
                let i = match r.region.axis {
                    1 => 1,
                    2 => 0,
                    _ => return Err("crossing_unpaired_seam"),
                };
                let pair = &owners[&p.id].walls[i];
                let edge = pair
                    .get(usize::from(!r.region.upper))
                    .ok_or("crossing_missing_wall")?
                    .0;
                (&s[i], "pocket_wall", Some(edge))
            };
            r.feature = format!(
                "feature/{}/{}",
                owner.contour,
                if edge.is_some() { "wall" } else { "floor" }
            );
            r.lineage = object([
                ("operation_id", Json::String(owner.op.clone())),
                ("role", Json::String(role.into())),
            ]);
            if let (Some(e), Json::Object(l)) = (edge, &mut r.lineage) {
                l.insert("sketch_entity_id".into(), Json::String(e.into()));
            }
        }
        // Fitting knots do not split the design face.
        if let Some(old) = body
            .boundary_regions
            .iter_mut()
            .rev()
            .take_while(|v| v.region.parent_id == r.region.parent_id)
            .find(|v| {
                v.region.axis == r.region.axis
                    && v.region.upper == r.region.upper
                    && v.region.domain[1] == r.region.domain[1]
                    && v.region.domain[0][1] == r.region.domain[0][0]
                    && v.feature == r.feature
                    && v.lineage == r.lineage
                    && v.metadata == r.metadata
            })
        {
            old.region.domain[0][1] = r.region.domain[0][1];
        } else {
            body.boundary_regions.push(r)
        }
    }

    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok(body)
}
pub(super) fn cut<const TANGENT: bool, const BALANCED: bool>(
    section: &SectionHistory,
    entry: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
    band: Option<&Q>,
) -> Result<NurbsBody> {
    let mut recipe = section.recipe()?;
    let mut design = parse_section(&recipe)?;
    if design.operations.len() != 1 || frame.y_axis[2].abs() != Q::one() {
        return Err(NO);
    }
    let a = design.operations.remove(0);
    if a.add || a.z != [Q::zero(), design.height] {
        return Err(NO);
    }
    if let Json::Object(f) = &mut recipe {
        f.insert("operations".into(), Json::Array(vec![]));
    }
    let stock = local(&SectionHistory::new(recipe)?.body()?, frame)?;
    let bounds = box_bounds(&stock, entry)?;
    let floor = -depth;
    if floor <= bounds[2][0] || floor >= bounds[2][1] {
        return Err(NO);
    }
    let side = parse_section(&checked_recipe(
        &bounds,
        profile.field("id")?.text()?,
        depth,
        profile,
    )?)?
    .operations
    .remove(0);
    let s = [
        sweep(a.contour, a.operation_id, Some(frame))?,
        sweep(side.contour, side.operation_id, None)?,
    ];
    if s[0].ends[1] <= s[1].ends[0] || s[1].ends[1] <= s[0].ends[0] {
        return Err(NO);
    }
    let mut body = assemble::<TANGENT, BALANCED>(&stock, &bounds, &s, &floor, band)?;
    world(&mut body, frame)?;
    Ok(body)
}
