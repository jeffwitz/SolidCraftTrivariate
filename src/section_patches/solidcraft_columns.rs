//! Explicit, checked intake for the optional layered-section operator.
mod construct;
mod frame;
mod joins;
mod radii;
mod tangencies;
pub use construct::{Construction, FinishRoute, GeometryReview, Placement, Spatial};
pub(crate) use tangencies::Tangency;
mod separated;
use super::transverse_profile::decimals;
use crate::{
    curved_skeleton::decimal,
    exact::{bezier::Q, vector::encode_homogeneous_q},
    json::{object, parse, Json},
};
pub(crate) use frame::BoxSection;
pub use frame::ColumnFrame;
use num_traits::{One, Signed, Zero};
pub use separated::separated;
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;
type Point = [Q; 2];
fn num(x: impl ToString) -> Json {
    Json::Number(x.to_string())
}
fn string(x: impl ToString) -> Json {
    Json::String(x.to_string())
}
fn array(v: &mut Json) -> Result<&mut Vec<Json>> {
    match v {
        Json::Array(a) => Ok(a),
        _ => Err("expected array"),
    }
}
fn fields(v: &mut Json) -> Result<&mut BTreeMap<String, Json>> {
    match v {
        Json::Object(o) => Ok(o),
        _ => Err("expected object"),
    }
}
fn net(rows: Vec<[Q; 4]>) -> Result<Json> {
    Ok(Json::Array(
        encode_homogeneous_q(&rows)?
            .into_iter()
            .map(|[x, y, _, w]| Json::Array(vec![num(x), num(y), num(w)]))
            .collect(),
    ))
}
fn entity(id: &str, points: &[Point], weights: &[i32]) -> Result<Json> {
    let rows = points
        .iter()
        .zip(weights)
        .map(|([x, y], &w)| {
            let w = Q::from_integer(w.into());
            [x * &w, y * &w, Q::zero(), w]
        })
        .collect();
    let knots = [0, 1]
        .into_iter()
        .flat_map(|v| vec![num(v); points.len()])
        .collect();
    Ok(object([
        ("id", string(id)),
        ("degree", num(points.len() - 1)),
        ("knots", Json::Array(knots)),
        ("controls", net(rows)?),
    ]))
}
fn polygon(points: &[Point], ids: &[String]) -> Result<Json> {
    if points.len() < 3 || points.len() != ids.len() {
        return Err("invalid polygon or missing edge lineage");
    }
    let mut entities = Vec::new();
    for (i, id) in ids.iter().enumerate() {
        entities.push(entity(
            id,
            &[points[i].clone(), points[(i + 1) % points.len()].clone()],
            &[1, 1],
        )?);
    }
    Ok(Json::Array(entities))
}
/// SolidCraft traverses a circular arc counterclockwise from a to b.
/// Split only at quarter turns, preserving a single source entity and
/// distinct knot intervals. With t = tan(sweep/2) the homogeneous weights
/// are normally [1,1,1+t²]. A final clock λ gives [1,λ,λ²(1+t²)].
/// The last weight starts the next span.
fn arc(
    id: &str,
    center: Point,
    start: Point,
    end: Point,
    envelope: &mut radii::Envelope,
) -> Result<Json> {
    let (center, clock) = envelope.reconcile(id, center, &start, &end)?;
    use crate::exact::planar::{cross2, dot, sub};
    let mut u = sub(&start, &center);
    let v = sub(&end, &center);
    let r2 = dot(&u, &u);
    if r2 != dot(&v, &v) {
        return Err("uncertified circular arc");
    }
    let mut scale = Q::one();
    let control = |p: &Point, w: &Q| {
        [
            (&center[0] + &p[0]) * w,
            (&center[1] + &p[1]) * w,
            Q::zero(),
            w.clone(),
        ]
    };
    let mut rows = vec![control(&u, &scale)];
    let mut knots = vec![num(0); 3];
    for k in 1..=4 {
        let dot = dot(&u, &v);
        let cross = cross2(&u, &v);
        let last = cross.is_positive() && !dot.is_negative();
        let normal = [-&u[1], u[0].clone()];
        let t = if last { cross / (&r2 + dot) } else { Q::one() };
        let pole = [0, 1].map(|i| &u[i] + &t * &normal[i]);
        // A projective last-span clock is available for a bounded input.
        // Exact arcs keep the original controls, knots and parameterisation.
        if last && k % 2 == 0 && !clock.is_one() {
            rows.push(control(&pole, &(&scale * &clock)));
            scale *= clock.pow(2);
        } else {
            rows.push(control(&pole, &scale));
        }
        scale *= Q::one() + &t * &t;
        u = if last { v.clone() } else { normal };
        rows.push(control(&u, &scale));
        knots.extend([num(k), num(k)]);
        if last {
            knots.push(num(k));
            return Ok(object([
                ("id", string(id)),
                ("degree", num(2)),
                ("knots", Json::Array(knots)),
                ("controls", net(rows)?),
            ]));
        }
    }
    Err("unresolved circular sweep")
}

fn circle([x, y]: Point, r: Q, id: &str) -> Result<Json> {
    if !r.is_positive() {
        return Err("expected positive radius");
    }
    let mut u = [r, Q::zero()];
    let mut curves = vec![];
    for i in 0..4 {
        let v = [-&u[1], u[0].clone()];
        let p = [
            [&x + &u[0], &y + &u[1]],
            [&x + &u[0] + &v[0], &y + &u[1] + &v[1]],
            [&x + &v[0], &y + &v[1]],
        ];
        curves.push(entity(&format!("{id}/{i}"), &p, &[1, 1, 2])?);
        u = v;
    }
    Ok(Json::Array(curves))
}
fn xy(v: &Json) -> Result<Point> {
    let [x, y] = v.items()? else {
        return Err("expected XY");
    };
    Ok([decimal(x)?, decimal(y)?])
}
fn normalize_loop(input: &mut Json) -> Result<()> {
    let o = fields(input)?;
    if let Some(vertices) = o.get("vertices") {
        let vs = vertices.items()?;
        let points = vs.iter().map(xy).collect::<Result<Vec<_>>>()?;
        if vs
            .iter()
            .all(|v| v.items().unwrap().iter().all(|x| x.number::<i64>().is_ok()))
        {
            return Ok(());
        }
        if o.contains_key("nurbs_entities") {
            return Err("ambiguous loop");
        }
        let ids = o
            .get("entity_ids")
            .ok_or("missing entity_ids")?
            .items()?
            .iter()
            .map(|x| Ok(x.text()?.to_owned()))
            .collect::<Result<Vec<_>>>()?;
        o.insert("nurbs_entities".into(), polygon(&points, &ids)?);
        o.remove("vertices");
        o.remove("entity_ids");
    } else {
        for e in array(o.get_mut("nurbs_entities").ok_or("missing entities")?)? {
            let controls = fields(e)?.get_mut("controls").ok_or("missing controls")?;
            let mut rows = vec![];
            let mut integral = true;
            for row in controls.items()? {
                let [x, y, w] = row.items()? else {
                    return Err("expected XYW");
                };
                integral &= row.items()?.iter().all(|v| v.number::<i64>().is_ok());
                rows.push([decimal(x)?, decimal(y)?, Q::zero(), decimal(w)?]);
            }
            if !integral {
                *controls = net(rows)?;
            }
        }
    }
    Ok(())
}
/// Convert decimal XY and XYW tokens using one integer scale per entity.
pub fn decimal_recipe(input: &Json) -> Result<Json> {
    let mut out = input.clone();
    let o = fields(&mut out)?;
    normalize_loop(o.get_mut("outer").ok_or("missing stock")?)?;
    for op in array(o.get_mut("operations").ok_or("missing operations")?)? {
        normalize_loop(op)?;
    }
    Ok(out)
}

pub(crate) mod units;
pub(super) use units::millimetres as raw_literal;

fn scalar(v: &Json) -> Result<Q> {
    match v {
        Json::String(s) => decimal(&parse(s).map_err(|_| "expected dimensionless number")?),
        _ => decimal(v),
    }
}
pub(super) fn axis_components(v: &Json) -> Result<[Q; 3]> {
    let [x, y, z] = v.items()? else {
        return Err("expected direction");
    };
    Ok([scalar(x)?, scalar(y)?, scalar(z)?])
}
fn literal(v: &Json) -> Result<Q> {
    let x = raw_literal(v)?;
    decimals(&x).map_err(|_| "dimension outside the host quantum")?;
    Ok(x)
}
pub(super) fn xyz(v: &Json) -> Result<[Q; 3]> {
    let [x, y, z] = v.items()? else {
        return Err("expected XYZ");
    };
    Ok([literal(x)?, literal(y)?, literal(z)?])
}
fn allowed(v: &Json, keys: &[&str]) -> Result<()> {
    let Json::Object(o) = v else {
        return Err("expected object");
    };
    if o.keys().any(|k| !keys.contains(&k.as_str())) {
        return Err("unsupported fields");
    }
    Ok(())
}
fn selected(profiles: &Json, sets: &[BTreeSet<String>]) -> Result<Vec<bool>> {
    if profiles.field("type")?.text()? == "all" {
        profiles.keys(&["type"])?;
        return Ok(vec![true; sets.len()]);
    }
    profiles.keys(&["type", "loops", "sides"])?;
    if profiles.field("type")?.text()? != "curves" {
        return Err("unsupported profile selection");
    }
    let loops = profiles.field("loops")?.items()?;
    let sides = profiles.field("sides")?.items()?;
    if loops.is_empty() || loops.len() != sides.len() {
        return Err("missing selected regions");
    }
    let mut mask = vec![false; sets.len()];
    for (row, uses) in loops.iter().zip(sides) {
        let members = row
            .items()?
            .iter()
            .map(|j| j.text().map(str::to_owned))
            .collect::<Result<BTreeSet<_>>>()?;
        let i = sets
            .iter()
            .position(|v| v == &members)
            .ok_or("selection needs complete source loops")?;
        if mask[i] || members.len() != row.items()?.len() || uses.items()?.len() != members.len() {
            return Err("ambiguous profile selection");
        }
        let mut names = BTreeSet::new();
        for entry in uses.items()? {
            let key = entry.field("curve")?.text()?;
            if !members.contains(key)
                || !names.insert(key)
                || !matches!(entry.field("side")?.text()?, "left" | "right" | "inside")
            {
                return Err("unresolved profile side");
            }
        }
        mask[i] = true;
    }
    Ok(mask)
}
fn sketch(
    f: &Json,
    prefix: &str,
    profiles: &Json,
    envelope: &mut radii::Envelope,
    circles: &mut BTreeSet<usize>,
) -> Result<(Vec<Json>, Q, Vec<bool>)> {
    let plane = f.field("plane")?;
    let (base, z) = if plane.field("type")?.text()? == "offset" {
        plane.keys(&["type", "base", "distance"])?;
        (plane.field("base")?, literal(plane.field("distance")?)?)
    } else {
        (plane, Q::zero())
    };
    base.keys(&["type", "name"])?;
    if base.field("type")?.text()? != "origin" || base.field("name")?.text()? != "XY" {
        return Err("expected XY origin or offset plane");
    }
    let data = f.field("sketch")?;
    allowed(data, &["curves", "points", "constraints", "counters"])?;
    let points = data.field("points")?.items()?;
    let point = |i: usize| -> Result<Point> {
        let p = xy(points.get(i).ok_or("missing sketch point")?.field("pos")?)?;
        for x in &p {
            decimals(x).map_err(|_| "sketch point outside the host quantum")?;
        }
        Ok(p)
    };
    let mut curves = vec![];
    for c in data.field("curves")?.items()? {
        if !c.field("construction")?.bool()? {
            curves.push(c);
        }
    }
    let mut loops = vec![];
    let mut sets = vec![];
    let mut members = BTreeSet::new();
    let mut names = BTreeSet::new();
    let mut path = vec![];
    let mut ids = vec![];
    let mut arcs = BTreeMap::new();
    let mut next = None;
    let mut seen = BTreeSet::new();
    for c in curves {
        let name = c.field("id")?.text()?.to_owned();
        if name.is_empty() || !names.insert(name.clone()) {
            return Err("ambiguous source curve");
        }
        if c.field("type")?.text()? == "circle" {
            sets.push(BTreeSet::from([name]));
            c.keys(&["id", "type", "construction", "c", "r"])?;
            let id = format!("{prefix}/{}", c.field("id")?.text()?);
            circles.insert(loops.len());
            loops.push(circle(
                point(c.field("c")?.number()?)?,
                literal(c.field("r")?)?,
                &id,
            )?);
            continue;
        }
        match c.field("type")?.text()? {
            "line" => c.keys(&["id", "type", "construction", "a", "b"])?,
            "arc" => {
                c.keys(&["id", "type", "construction", "a", "b", "c"])?;
                arcs.insert(path.len(), point(c.field("c")?.number()?)?);
            }
            _ => return Err("expected lines, arcs or a circle"),
        }
        let a = c.field("a")?.number::<usize>()?;
        if next.is_some_and(|n| n != a) || !seen.insert(a) {
            return Err("expected one ordered loop");
        }
        next = Some(c.field("b")?.number::<usize>()?);
        members.insert(name);
        path.push((a, point(a)?));
        ids.push(format!("{prefix}/{}", c.field("id")?.text()?));

        if next == path.first().map(|p| p.0) {
            let pts: Vec<_> = path.drain(..).map(|p| p.1).collect();
            if arcs.is_empty() {
                loops.push(polygon(&pts, &ids)?);
            } else {
                let mut entities = vec![];
                for (i, key) in ids.iter().enumerate() {
                    let a = pts[i].clone();
                    let b = pts[(i + 1) % pts.len()].clone();
                    entities.push(if let Some(center) = arcs.remove(&i) {
                        arc(key, center, a, b, envelope)?
                    } else {
                        entity(key, &[a, b], &[1, 1])?
                    });
                }
                loops.push(Json::Array(entities));
            }
            sets.push(std::mem::take(&mut members));
            ids.clear();
            next = None;
        }
    }
    if next.is_some() || loops.is_empty() {
        return Err("empty or open sketch");
    }
    Ok((loops, z, selected(profiles, &sets)?))
}
fn profile(
    f: &Json,
    id: &str,
    sketches: &BTreeMap<u64, &Json>,
    envelope: &mut radii::Envelope,
    circles: &mut BTreeSet<usize>,
) -> Result<(Vec<Json>, Q, Q, Vec<bool>)> {
    let kind = f.field("type")?.text()?;
    let mut keys = vec![
        "id",
        "name",
        "operation",
        "type",
        "body_names",
        "param_names",
        "suppressed",
    ];
    let mut extra = match kind {
        "box" => vec!["corner", "length", "width", "height"],
        "cylinder" => vec!["base", "height", "axis", "radius"],
        "extrude" => vec!["extent", "profiles", "sketch"],
        _ => return Err("unsupported feature"),
    };
    // Replayed joins may repeat the unchanged single output name.
    if let Ok(split) = f.field("split_names") {
        if f.field("operation")?.text()? != "join"
            || split != f.field("body_names")?
            || !matches!(split.items()?, [name] if !name.text()?.trim().is_empty())
        {
            return Err("unsupported body split or ambiguous join output");
        }
        keys.push("split_names");
    }
    keys.append(&mut extra);
    allowed(f, &keys)?;
    let mut selection = vec![true];
    let (entities, z, d) = match kind {
        "box" => {
            let [x, y, z] = xyz(f.field("corner")?)?;
            let l = literal(f.field("length")?)?;
            let w = literal(f.field("width")?)?;
            if !l.is_positive() || !w.is_positive() {
                return Err("expected positive box dimensions");
            }
            let points = [
                [x.clone(), y.clone()],
                [&x + &l, y.clone()],
                [&x + &l, &y + &w],
                [x, &y + &w],
            ];
            let ids = (0..points.len())
                .map(|i| format!("{id}/{i}"))
                .collect::<Vec<_>>();
            (
                vec![polygon(&points, &ids)?],
                z,
                literal(f.field("height")?)?,
            )
        }
        "cylinder" => {
            let [x, y, z] = xyz(f.field("base")?)?;
            let [a, b, c] = axis_components(f.field("axis")?)?;
            if !a.is_zero() || !b.is_zero() || !c.abs().is_one() {
                return Err("expected vertical unit axis");
            }
            circles.insert(0);
            (
                vec![circle([x, y], literal(f.field("radius")?)?, id)?],
                z,
                c * literal(f.field("height")?)?,
            )
        }
        _ => {
            let extent = f.field("extent")?;
            extent.keys(&["direction", "convention", "distance"])?;
            let profiles = f.field("profiles")?;
            if extent.field("convention")?.text()? != "total_distance"
                || extent.field("direction")?.text()? != "positive"
            {
                return Err("expected all profiles and signed distance");
            }
            let source = f.field("sketch")?.number::<u64>()?;
            let (curves, z, mask) = sketch(
                sketches.get(&source).ok_or("missing active sketch")?,
                &format!("{id}/sketch-{source}"),
                profiles,
                envelope,
                circles,
            )?;
            selection = mask;
            (curves, z, literal(extent.field("distance")?)?)
        }
    };
    if d.is_zero() {
        return Err("zero height");
    }
    let top = &z + &d;
    if d.is_negative() {
        Ok((entities, top, z, selection))
    } else {
        Ok((entities, z, top, selection))
    }
}

pub(crate) struct Feature {
    pub id: String,
    pub add: bool,
    pub z: [Q; 2],
    pub loops: Vec<crate::curved_skeleton::Loop>,
    pub selected: Vec<bool>,
    // Generated quadrants of complete circles have no authored seam.
    pub circles: BTreeSet<usize>,
    pub tangencies: Vec<Tangency>,
    pub joints: Vec<joins::Joint>,
    /// Maximum displacement by source arc, in the same frame as the loops.
    pub enclosures: BTreeMap<String, Q>,
}
#[derive(Default)]
struct Timeline<'a> {
    envelope: radii::Envelope,
    sketches: BTreeMap<u64, &'a Json>,
    seen: BTreeSet<u64>,
    base: Option<(String, Json, Q)>,
    ops: Vec<Json>,
    ordered: Option<Vec<Feature>>,
}
impl<'a> Timeline<'a> {
    fn add(&mut self, c: &'a Json, script: &Json) -> Result<()> {
        if c.field("command")?.text()? != "timeline.add" {
            return Err("unsupported command");
        }
        let params = c.field("params")?;
        params.keys(&["feature"])?;
        let f = params.field("feature")?;
        let key = f.field("id")?.number::<u64>()?;
        if !self.seen.insert(key) {
            return Err("duplicate feature id");
        }
        if f.field("suppressed")?.bool()? {
            return Ok(());
        }
        if f.field("type")?.text()? == "sketch" {
            allowed(
                f,
                &[
                    "id",
                    "type",
                    "name",
                    "plane",
                    "sketch",
                    "suppressed",
                    "param_names",
                ],
            )?;
            self.sketches.insert(key, f);
            return Ok(());
        }
        let id = format!("feature-{key}");
        // A named initial stock may repeat the resolved identity in
        // a timeline exported by the host. Share the strict bridge
        // reader, including its release and name equality checks.
        if let Ok(names) = f.field("requested_body_names") {
            crate::solidcraft_bridge::validate_history_metadata(script)?;
            if f.field("operation")?.text()? != "new_body"
                || !matches!(names.items()?,[name] if !name.text()?.trim().is_empty())
            {
                return Err("expected one unambiguous initial stock name");
            }
        }
        let source = crate::solidcraft_bridge::extrusion_fields(script, f)?;
        let mut circles = BTreeSet::new();
        let (curves, lo, hi, selected) = profile(
            &source,
            &id,
            &self.sketches,
            &mut self.envelope,
            &mut circles,
        )?;
        if let Some(history) = self.ordered.as_mut() {
            let add = match (history.is_empty(), f.field("operation")?.text()?) {
                (true, "new_body") | (false, "join") => true,
                (false, "cut") => false,
                _ => return Err("expected one initial stock, then joins or cuts"),
            };
            let mut loops = curves
                .into_iter()
                .enumerate()
                .map(|(i, entities)| {
                    let contour = object([
                        ("id", string(format!("{id}/loop-{i}"))),
                        ("nurbs_entities", entities),
                    ]);
                    crate::curved_skeleton::profile_loop(&contour)
                })
                .collect::<Result<Vec<_>>>()?;
            let (tangencies, profile) = tangencies::read(&source, &id, &self.sketches)?;
            let joints = profile.restore(&mut loops, &selected, &mut self.envelope)?;
            history.push(Feature {
                circles,
                enclosures: std::mem::take(&mut self.envelope.by_arc),
                tangencies,
                joints,
                id,
                add,
                z: [lo, hi],
                loops,
                selected,
            });
            return Ok(());
        }
        if f.field("profiles")
            .is_ok_and(|p| p.field("type").and_then(Json::text) != Ok("all"))
        {
            return Err("expected all profiles");
        }
        let [curves] = curves.try_into().map_err(|_| "expected a single profile")?;
        let mut contour = object([("id", string(&id)), ("nurbs_entities", curves)]);
        let op = f.field("operation")?.text()?;
        if op == "new_body" {
            if self.base.is_some() || !lo.is_zero() {
                return Err("expected one stock starting at z=0");
            }
            self.base = Some((id, contour, hi));
        } else {
            let (_, _, h) = self.base.as_ref().ok_or("missing stock")?;
            let material = match op {
                "join" if &lo == h => "add",
                "cut" if !lo.is_negative() && (&hi <= h || lo.is_zero()) => "remove",
                _ => return Err("unsupported material operation or height interval"),
            };
            let o = fields(&mut contour)?;
            o.insert("operation_id".into(), string(id));
            o.insert("operation".into(), string(material));
            o.insert(
                "z_interval_mm".into(),
                Json::Array(vec![decimals(&lo)?, decimals(&hi)?]),
            );
            self.ops.push(contour);
        }
        Ok(())
    }
}
/// Translate a complete export or its script. Diagnostics are accumulated
/// before returning, with no partial recipe on refusal.
pub fn timeline_recipe(input: &Json) -> std::result::Result<Json, String> {
    let (recipe, bound) = timeline_with_enclosure(input)?;
    if bound.is_some() {
        return Err("rounded input needs a profile bound; use timeline_with_enclosure".into());
    }
    Ok(recipe)
}

/// Explicit translation for clients that can disclose the profile bound in mm.
pub fn timeline_with_enclosure(input: &Json) -> std::result::Result<(Json, Option<Q>), String> {
    let timeline = read(input, false)?;
    let (id, outer, h) = timeline.base.unwrap();
    Ok((
        object([
            ("family", string("sketch_layers_v2")),
            ("base_operation_id", string(id)),
            ("height_mm", decimals(&h)?),
            ("outer", outer),
            ("operations", Json::Array(timeline.ops)),
        ]),
        timeline.envelope.maximum,
    ))
}

pub(crate) fn ordered(input: &Json) -> std::result::Result<Vec<Feature>, String> {
    let (features, bound) = ordered_with_enclosure(input)?;
    if bound.is_some() {
        return Err("this operand needs an exact source profile".into());
    }
    Ok(features)
}

pub(crate) fn ordered_with_enclosure(
    input: &Json,
) -> std::result::Result<(Vec<Feature>, Option<Q>), String> {
    let timeline = read(input, true)?;
    Ok((timeline.ordered.unwrap(), timeline.envelope.maximum))
}

/// Repeat the exact, pre-partition intake for callers displaying a plan
/// before consuming it. Inactive sketches cannot contribute to this limit.
fn profile_limit(input: &Json) -> std::result::Result<Option<Q>, String> {
    let (local, frame) = units::normalize(input)?;
    Ok(ordered_with_enclosure(&local)?.1.map(|r| r * frame.unit))
}
fn read(input: &Json, ordered: bool) -> std::result::Result<Timeline<'_>, String> {
    let mut errors = vec![];
    if let Ok(omitted) = input.field("omitted") {
        for item in omitted.items()? {
            if item.text() != Ok("the Home view") {
                errors.push(format!("omitted {item}"))
            }
        }
    }
    let script = input.field("script").unwrap_or(input);
    let commands = script.field("commands")?.items()?;
    if let Ok(n) = input.field("steps") {
        if n.number::<usize>()? != commands.len() {
            errors.push("inconsistent step count".into())
        }
    }
    let mut timeline = Timeline {
        ordered: ordered.then(Vec::new),
        ..Timeline::default()
    };
    for (i, c) in commands.iter().enumerate() {
        if let Err(e) = timeline.add(c, script) {
            let label = c
                .field("params")
                .and_then(|p| p.field("feature"))
                .map(|f| {
                    ["id", "type", "name"]
                        .iter()
                        .filter_map(|k| f.field(k).ok())
                        .map(Json::to_string)
                        .collect::<Vec<_>>()
                        .join(" ")
                })
                .unwrap_or_else(|_| c.field("command").map(Json::to_string).unwrap_or_default());
            errors.push(format!("step {} {label}: {e}", i + 1))
        }
    }
    if timeline.base.is_none() && timeline.ordered.as_ref().is_none_or(Vec::is_empty) {
        errors.push("no supported stock".into())
    }
    if !errors.is_empty() {
        return Err(errors.join("\n"));
    }
    Ok(timeline)
}
