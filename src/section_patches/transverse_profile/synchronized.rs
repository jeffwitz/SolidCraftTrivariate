//! Native difference of a through sweep and a transverse blind or through sweep.
//! A blind tool keeps a backing. A through tool removes the entire depth.
//! T junctions terminate both splits at the projection extrema.
use super::*;
use crate::{
    constraint_system::Ratio,
    curved_skeleton::{parse_section, Loop},
    nurbs_body::{assembly::incidence, geometry::pieces},
};
mod blind;
mod graph;
pub(in crate::section_patches) use blind::blind_pair;
pub mod mixed;
mod projection;
mod wedge;
use graph::Branch;
const NO: &str = "lateral_section_no_certified_separator";
struct Sweep {
    compact: bool,
    contour: String,
    arcs: Vec<Branch>,
    op: String,
    ends: [Q; 2],
    walls: [Option<projection::Wall>; 2],
}
fn sweep(
    contour: Loop,
    op: String,
    frame: Option<&PocketFrame>,
    floor: Option<&Q>,
) -> Result<Sweep> {
    let name = contour.recipe_id.clone();
    let mut arcs = vec![];
    let mut flats = vec![];
    for s in contour.spans {
        let scale = &s.controls[0][2];
        if s.controls.iter().any(|h| !h[2].is_positive()) {
            return Err("crossing_invalid_weight");
        }
        let mut p = vec![];
        for h in &s.controls {
            let [a, b, w] = h.each_ref().map(|v| v / scale);
            p.push(if let Some(f) = frame {
                let v = [a - &f.origin[0] * &w, b - &f.origin[1] * &w, Q::zero()];
                [dot3_q(&v, &f.x_axis), dot3_q(&v, &f.normal), w]
            } else {
                [a, b, w]
            });
        }
        if let Some(w) = projection::wall(&p, &s.entity_id)? {
            flats.push(w)
        } else {
            arcs.extend(graph::branches(p, s.entity_id, floor)?);
        }
    }
    let ends = limits(arcs.iter().flat_map(|b| b.range.clone()))?;
    let mut walls = [None, None];
    for w in flats {
        let k = ends
            .iter()
            .position(|v| v == &w.x)
            .ok_or("crossing_interior_jump")?;
        if walls[k].replace(w).is_some() {
            return Err("crossing_ambiguous_wall");
        }
    }
    Ok(Sweep {
        compact: false,
        contour: name,
        arcs,
        op,
        ends,
        walls,
    })
}
struct Strip<'a> {
    x: Vec<Q>,
    walls: [Vec<(&'a Branch, Vec<Q>)>; 2],
}
fn strips<'a, const TANGENT: bool, const BALANCED: bool, const SMOOTH: bool>(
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
        let pole = [0, 1].map(|i| s.iter().any(|a| a.ends[i] == w[i] && a.walls[i].is_none()));
        let d = (&w[1] - &w[0]) / Q::from_integer(3.into());
        let joints = [0, 1].map(|i| TANGENT && s.iter().any(|a| a.ends.contains(&w[i])));
        let mut r = if s[0].compact {
            graph::circular::fit(&arcs, w)
                .map(Ok)
                .unwrap_or_else(|| fit_strip::<BALANCED>(&arcs, w, pole, joints, d))?
        } else {
            fit_strip::<BALANCED>(&arcs, w, pole, joints, d)?
        };
        if SMOOTH {
            mixed::direct::interpolate(&arcs, &mut r)?;
        }
        for (i, pair) in r.walls.iter_mut().enumerate() {
            if pair.is_empty() {
                continue;
            }
            let (lo, hi) = if i == 0 {
                (&bounds[2][0], &bounds[2][1])
            } else {
                (&bounds[1][0], &bounds[1][1])
            };
            if pair[0].1[1] > pair[1].1[1] {
                pair.swap(0, 1)
            }
            for (j, (a, b)) in pair[0].1.iter().zip(&pair[1].1).enumerate() {
                let end = if j == 0 && s[i].ends[0] == w[0] {
                    Some(0)
                } else if j + 1 == r.x.len() && s[i].ends[1] == w[1] {
                    Some(1)
                } else {
                    None
                };
                let ordered = match end {
                    Some(k) => match &s[i].walls[k] {
                        Some(w) => a == &w.range[0] && b == &w.range[1],
                        None => a == b,
                    },
                    None => a < b,
                };
                if a <= lo || b >= hi || !ordered || (i == 0 && b <= floor) {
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
                .map(|v| v.iter().map(|b| (*b, vec![])).collect()),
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
    parent_rows(out, deg, net, deg[1] + 1)
}
fn parent_rows(
    out: &mut Vec<NurbsVolume>,
    deg: [usize; 3],
    net: Vec<[Q; 4]>,
    rows: usize,
) -> Result<()> {
    let shape = [net.len() / (rows * 2), rows, 2];
    let mut knots = [vec![], vec![], vec![]];
    for i in 0..3 {
        knots[i] = crate::nurbs_volume::uniform_bezier_knots(shape[i], deg[i])?;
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

fn slab(
    out: &mut Vec<NurbsVolume>,
    s: &Strip,
    i0: usize,
    i1: usize,
    z: [&Vec<Q>; 2],
    d: [&Vec<Q>; 2],
) -> Result<()> {
    let mut net = vec![];
    for i in i0..=i1 {
        for h in z {
            for t in d {
                net.push([s.x[i].clone(), h[i].clone(), t[i].clone(), Q::one()])
            }
        }
    }
    parent(out, [3, 1, 1], net)
}
fn fill(
    out: &mut Vec<NurbsVolume>,
    s: &Strip,
    b: &Bounds,
    f: &Q,
    band: Option<&Q>,
    wedges: &mut wedge::Tips,
    hidden_floor: Option<&Q>,
) -> Result<()> {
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
        p: &'a [(&Branch, Vec<Q>)],
    ) -> Vec<(&'a Vec<Q>, &'a Vec<Q>)> {
        if p.is_empty() {
            vec![(l, h)]
        } else {
            vec![(l, &p[0].1), (&p[1].1, h)]
        }
    }
    if let Some(z) = hidden_floor {
        // The entire floor is hidden in the other void. No artificial
        // internal cut belongs on the far side of the through opening.
        if depth.is_empty() {
            if !height.is_empty() {
                return Err("uncovered blind floor");
            }
            return slab(out, s, 0, last, [&low, &high], [&back, &near]);
        }
        if !height.is_empty()
            && (depth[0].1.iter().any(|d| d >= z) || depth[1].1.iter().any(|d| d <= z))
        {
            return Err("unproved immersion of the blind end");
        }
        slab(out, s, 0, last, [&low, &high], [&back, &depth[0].1])?;
        for (lo, hi) in intervals(&low, &high, height) {
            slab(out, s, 0, last, [lo, hi], [&depth[1].1, &near])?;
        }
        return Ok(());
    }
    // With no backing the remaining material is the Cartesian product
    // of BOTH interval complements. Nothing tapers into an artificial
    // zero-thickness floor. Adjacent strips share their exact subfaces.
    if f == &b[2][0] {
        if band.is_some() {
            return Err("a through opening cannot use a blind treatment band");
        }
        for (lo, hi) in intervals(&low, &high, height) {
            for (a, c) in intervals(&back, &near, depth) {
                slab(out, s, 0, last, [lo, hi], [a, c])?;
            }
        }
        return Ok(());
    }
    let inside = !depth.is_empty() && depth[0].1.iter().all(|v| v <= f);
    if inside {
        // Transport both varying side traces through the backing as knots
        // of a single parent. Full-height affine strips would feed different
        // endpoint heights around a closed cycle during conforming extraction.
        if !height.is_empty() && [0, last].iter().all(|&i| height[0].1[i] < height[1].1[i]) {
            let mut net = vec![];
            for i in 0..=last {
                for h in [&low, &height[0].1, &height[1].1, &high] {
                    for d in [&back, &depth[0].1] {
                        net.push([s.x[i].clone(), h[i].clone(), d[i].clone(), Q::one()]);
                    }
                }
            }
            parent_rows(out, [3, 1, 1], net, 4)?;
        } else {
            slab(out, s, 0, last, [&low, &high], [&back, &depth[0].1])?;
        }
    }
    for (lo, hi) in intervals(&low, &high, height) {
        if !inside {
            slab(out, s, 0, last, [lo, hi], [&back, &floor])?;
        }
        for (a, c) in intervals(&floor, &near, depth) {
            if c != &near {
                if !inside {
                    wedge::gap(out, s, [lo, hi], [a, c], wedges)?;
                }
            } else if let Some(depth) = band {
                let mid = solid(&(&near[0] - depth));
                if a.iter().zip(&mid).any(|(x, y)| x >= y) {
                    return Err("turn_clearance");
                }
                slab(out, s, 0, last, [lo, hi], [a, &mid])?;
                slab(out, s, 0, last, [lo, hi], [&mid, c])?;
            } else {
                slab(out, s, 0, last, [lo, hi], [a, c])?
            }
        }
    }
    if !inside && !height.is_empty() {
        let z = [&height[0].1, &height[1].1];
        let l = z[0][0] == z[1][0];
        let r = z[0][last] == z[1][last];
        let i = 3 * usize::from(l);
        let j = last - 3 * usize::from(r);
        if i > j {
            return Err(NO);
        }
        if i < j {
            slab(out, s, i, j, z, [&back, &floor])?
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
    assemble_with::<TANGENT, BALANCED>(b, s, floor, band, None, |r, k, h| {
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
        Ok(())
    })
}

fn assemble_with<const TANGENT: bool, const BALANCED: bool>(
    b: &Bounds,
    s: &[Sweep; 2],
    floor: &Q,
    band: Option<&Q>,
    hidden_floor: Option<&Q>,
    stock_face: impl Fn(&mut DesignBoundaryRegion, usize, &Q) -> Result<()>,
) -> Result<NurbsBody> {
    let mut parents = vec![];
    let mut owners = std::collections::BTreeMap::new();
    let rows = strips::<TANGENT, BALANCED, false>(s, b, floor)?;
    let mut wedges = std::collections::BTreeMap::new();
    for r in &rows {
        let n = parents.len();
        fill(&mut parents, r, b, floor, band, &mut wedges, hidden_floor)?;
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
        if projection::exposed(&mut body, &f, s, floor)? {
            continue;
        }
        let region = f.region;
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
            stock_face(&mut r, k, h)?;
        } else {
            let (owner, role, edge) = if plane(2, floor) {
                (&s[1], "pocket_floor", None)
            } else {
                let (i, upper) = if let Some(right) = wedges.get(&p.id) {
                    match (r.region.axis, r.region.upper) {
                        (0, false) => (0, true),
                        (2, upper) => (1, upper == *right),
                        _ => return Err("crossing_unpaired_tip"),
                    }
                } else {
                    (
                        match r.region.axis {
                            1 => 1,
                            2 => 0,
                            _ => return Err("crossing_unpaired_seam"),
                        },
                        r.region.upper,
                    )
                };
                let pair = &owners[&p.id].walls[i];
                let edge = pair
                    .get(usize::from(!upper))
                    .ok_or("crossing_missing_wall")?
                    .0;
                (&s[i], "pocket_wall", Some(edge.id.as_str()))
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
    let (stock, bounds, s, floor) = prepare_cut(
        section.recipe()?,
        entry,
        frame,
        depth,
        profile,
        band.is_none(),
    )?;
    let mut body = assemble::<TANGENT, BALANCED>(&stock, &bounds, &s, &floor, band)?;
    world(&mut body, frame)?;
    Ok(body)
}

// Share only the uncut stock audit and projected sketch events. Neither
// constructor consumes the other's partition or material volumes.
fn prepare_cut(
    mut recipe: Json,
    entry: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
    allow_through: bool,
) -> Result<(NurbsBody, Bounds, [Sweep; 2], Q)> {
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
    if floor < bounds[2][0] || (!allow_through && floor == bounds[2][0]) || floor >= bounds[2][1] {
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
    let s = ordered_pair(
        [
            (a.contour, a.operation_id),
            (side.contour, side.operation_id),
        ],
        Some(frame),
        (floor > bounds[2][0]).then_some(&floor),
    )?;
    Ok((stock, bounds, s, floor))
}

fn ordered_pair(
    profiles: [(Loop, String); 2],
    frame: Option<&PocketFrame>,
    floor: Option<&Q>,
) -> Result<[Sweep; 2]> {
    let [a, b] = profiles;
    let s = [sweep(a.0, a.1, frame, floor)?, sweep(b.0, b.1, None, None)?];
    if s[0].ends[1] <= s[1].ends[0] || s[1].ends[1] <= s[0].ends[0] {
        return Err(NO);
    }
    // Only the circular tool adapter has established the incidence
    // of two same-side turns. Keep the free profile contract unchanged.
    if frame.is_some() && floor.is_none() && s[0].ends.iter().any(|x| s[1].ends.contains(x)) {
        return Err("through profiles share a projection extremum");
    }
    Ok(s)
}

/// Each input contour is expressed in the shared projection frame:
/// x/depth for the through tool and x/height for the transverse tool.
/// Leave the original stock identifiers to the history adapter.
pub(in crate::section_patches) fn sweep_pair(
    b: &Bounds,
    floor: Option<&Q>,
    hidden: bool,
    compact: bool,
    profiles: [(Loop, String); 2],
    stock_face: impl Fn(&mut DesignBoundaryRegion, usize, bool) -> Result<()>,
) -> Result<NurbsBody> {
    let (active, inside) = if hidden { (None, floor) } else { (floor, None) };
    let mut s = ordered_pair(profiles, None, active)?;
    s[0].compact = compact;
    assemble_with::<false, true>(
        b,
        &s,
        active.unwrap_or(&b[2][0]),
        None,
        inside,
        |r, k, h| stock_face(r, k, h == &b[k][1]),
    )
}

pub(in crate::section_patches) struct Station {
    pub x: Vec<Q>,
    pub walls: [Option<[Vec<Q>; 2]>; 2],
}

/// Keep the same certified polynomial graphs for skew axes. The caller
/// embeds the coordinates in planes normal to both axes.
pub(in crate::section_patches) fn paired_stations(
    profiles: [(Loop, String); 2],
) -> Result<Vec<Station>> {
    let [a, b] = profiles;
    let s = [sweep(a.0, a.1, None, None)?, sweep(b.0, b.1, None, None)?];
    let span = limits(
        s.iter()
            .flat_map(|t| t.arcs.iter().flat_map(|r| r.range.clone())),
    )?;
    let width = &span[1] - &span[0];
    let guard = &width + Q::one();
    let bounds = [
        [&span[0] - &guard, &span[1] + &guard],
        [-&guard, guard.clone()],
        [-&guard, guard.clone()],
    ];
    let mut rows = strips::<false, true, false>(&s, &bounds, &bounds[2][0])?;
    if rows.len() < 3 {
        return Err("empty drill station range");
    }
    rows.pop();
    rows.remove(0);
    Ok(rows
        .into_iter()
        .map(|r| Station {
            x: r.x,
            walls: r.walls.map(|w| {
                if w.is_empty() {
                    None
                } else {
                    Some([w[0].1.clone(), w[1].1.clone()])
                }
            }),
        })
        .collect())
}
