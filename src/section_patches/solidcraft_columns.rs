//! Explicit, lossless intake for the optional layered-section operator.
use super::transverse_profile::decimals;
use crate::{
    curved_skeleton::decimal,
    exact::{bezier::Q, vector::encode_homogeneous_q},
    json::{object, parse, Json},
};
use num_traits::{One, Signed, Zero};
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

fn literal(v: &Json) -> Result<Q> {
    let x = match v {
        Json::String(s) => decimal(&parse(s).map_err(|_| "expected literal millimetres")?)?,
        _ => decimal(v)?,
    };
    decimals(&x).map_err(|_| "dimension outside the host quantum")?;
    Ok(x)
}
fn xyz(v: &Json) -> Result<[Q; 3]> {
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
fn sketch(f: &Json, prefix: &str) -> Result<(Json, Q)> {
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
    if let [c] = curves.as_slice() {
        if c.field("type")?.text()? == "circle" {
            c.keys(&["id", "type", "construction", "c", "r"])?;
            let id = format!("{prefix}/{}", c.field("id")?.text()?);
            return Ok((
                circle(
                    point(c.field("c")?.number()?)?,
                    literal(c.field("r")?)?,
                    &id,
                )?,
                z,
            ));
        }
    }
    let mut path = vec![];
    let mut ids = vec![];
    let mut next = None;
    let mut seen = BTreeSet::new();
    for c in curves {
        if c.field("type")?.text()? != "line" {
            return Err("expected one circle or one ordered polygon");
        }
        c.keys(&["id", "type", "construction", "a", "b"])?;
        let a = c.field("a")?.number::<usize>()?;
        if next.is_some_and(|n| n != a) || !seen.insert(a) {
            return Err("expected one ordered loop");
        }
        next = Some(c.field("b")?.number::<usize>()?);
        path.push((a, point(a)?));
        ids.push(format!("{prefix}/{}", c.field("id")?.text()?));
    }
    if next != path.first().map(|p| p.0) {
        return Err("open sketch");
    }
    Ok((
        polygon(&path.into_iter().map(|p| p.1).collect::<Vec<_>>(), &ids)?,
        z,
    ))
}
fn profile(f: &Json, id: &str, sketches: &BTreeMap<u64, &Json>) -> Result<(Json, Q, Q)> {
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
    keys.append(&mut extra);
    allowed(f, &keys)?;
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
            (polygon(&points, &ids)?, z, literal(f.field("height")?)?)
        }
        "cylinder" => {
            let [x, y, z] = xyz(f.field("base")?)?;
            let [a, b, c] = xyz(f.field("axis")?)?;
            if !a.is_zero() || !b.is_zero() || !c.abs().is_one() {
                return Err("expected vertical unit axis");
            }
            (
                circle([x, y], literal(f.field("radius")?)?, id)?,
                z,
                c * literal(f.field("height")?)?,
            )
        }
        _ => {
            let extent = f.field("extent")?;
            extent.keys(&["direction", "convention", "distance"])?;
            let profiles = f.field("profiles")?;
            profiles.keys(&["type"])?;
            if profiles.field("type")?.text()? != "all"
                || extent.field("convention")?.text()? != "total_distance"
                || extent.field("direction")?.text()? != "positive"
            {
                return Err("expected all profiles and signed distance");
            }
            let source = f.field("sketch")?.number::<u64>()?;
            let (curves, z) = sketch(
                sketches.get(&source).ok_or("missing active sketch")?,
                &format!("{id}/sketch-{source}"),
            )?;
            (curves, z, literal(extent.field("distance")?)?)
        }
    };
    if d.is_zero() {
        return Err("zero height");
    }
    let top = &z + &d;
    if d.is_negative() {
        Ok((entities, top, z))
    } else {
        Ok((entities, z, top))
    }
}

#[derive(Default)]
struct Timeline<'a> {
    sketches: BTreeMap<u64, &'a Json>,
    seen: BTreeSet<u64>,
    base: Option<(String, Json, Q)>,
    ops: Vec<Json>,
}
impl<'a> Timeline<'a> {
    fn add(&mut self, c: &'a Json) -> Result<()> {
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
        let (curves, lo, hi) = profile(f, &id, &self.sketches)?;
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
    let mut timeline = Timeline::default();
    for (i, c) in commands.iter().enumerate() {
        if let Err(e) = timeline.add(c) {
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
    if timeline.base.is_none() {
        errors.push("no supported stock".into())
    }
    if !errors.is_empty() {
        return Err(errors.join("\n"));
    }
    let (id, outer, h) = timeline.base.unwrap();
    Ok(object([
        ("family", string("sketch_layers_v2")),
        ("base_operation_id", string(id)),
        ("height_mm", decimals(&h)?),
        ("outer", outer),
        ("operations", Json::Array(timeline.ops)),
    ]))
}
