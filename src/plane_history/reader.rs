//! Strict reading of the commands. Every field is read or listed: an unknown
//! one could change the shape.

use super::{curve::Curve, HistoryError, Operation, PlaneHistory};
use crate::{
    exact::{
        bezier::Q,
        planar::{dot, sub, Point},
    },
    json::Json,
};
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::BTreeMap;

type Text<T> = Result<T, &'static str>;
type Result<T, E = HistoryError> = std::result::Result<T, E>;

/// Evaluated millimetre lengths only. An expression refuses.
fn number(value: &Json) -> Text<Q> {
    let text = match value {
        Json::Number(text) | Json::String(text) => text.trim(),
        _ => return Err("expected an evaluated length"),
    };
    let text = text.strip_suffix("mm").unwrap_or(text).trim_end();
    crate::curved_skeleton::decimal(&Json::Number(text.to_owned()))
        .map_err(|_| "expected an evaluated millimetre length")
}

fn numbers<const N: usize>(value: &Json) -> Text<[Q; N]> {
    let values: Vec<Q> = value.items()?.iter().map(number).collect::<Text<_>>()?;
    values.try_into().map_err(|_| "unexpected vector length")
}

fn allowed(value: &Json, keys: &[&str]) -> Text<()> {
    match value {
        Json::Object(o) if o.keys().all(|k| keys.contains(&k.as_str())) => Ok(()),
        _ => Err("unsupported field in the history"),
    }
}

fn feature_fields(f: &Json, own: &[&str]) -> Text<()> {
    const COMMON: [&str; 7] = [
        "id",
        "name",
        "type",
        "operation",
        "suppressed",
        "body_names",
        "param_names",
    ];
    allowed(f, &[COMMON.as_slice(), own].concat())
}

fn optional<'a>(object: &'a Json, key: &str) -> Option<&'a Json> {
    object.field(key).ok().filter(|v| **v != Json::Null)
}

/// The XY plane, or a plane parallel to it.
fn plane_height(plane: &Json) -> Text<Q> {
    let (base, height) = if plane.field("type")?.text()? == "offset" {
        plane.keys(&["type", "base", "distance"])?;
        (plane.field("base")?, number(plane.field("distance")?)?)
    } else {
        (plane, Q::zero())
    };
    base.keys(&["type", "name"])?;
    if base.field("type")?.text()? != "origin" || base.field("name")?.text()? != "XY" {
        return Err("unsupported sketch plane");
    }
    Ok(height)
}

/// The arc from `a` to `b` around `c`, counterclockwise, as pieces of at most
/// a quarter turn. The angle is only a proposal: intermediate points come from
/// rational rotations, so they are on the circle, and the last one must meet
/// `b` within half the curve tolerance. A saved sketch can hold rounded ends,
/// whose two radii differ.
fn arc(a: &Point, b: Option<&Point>, c: &Point, relative: &Q) -> Text<Vec<Curve>> {
    let degenerate = "degenerate sketch arc";
    let mut p = sub(a, c);
    let allowed = relative * relative * dot(&p, &p) / Q::from_integer(4.into());
    let (count, cosine, sine) = match b {
        None => (4, Q::zero(), Q::one()),
        Some(b) => {
            let angle = |v: Point| {
                let [x, y] = v.map(|q| q.to_f64().unwrap_or(f64::NAN));
                y.atan2(x)
            };
            let turn = (angle(sub(b, c)) - angle(p.clone())).rem_euclid(std::f64::consts::TAU);
            let count = (turn / std::f64::consts::FRAC_PI_2 - 1e-12).ceil().max(1.0);
            let t = Q::from_float((turn / count / 2.0).tan()).ok_or(degenerate)?;
            let d = Q::one() + &t * &t;
            (count as usize, (Q::one() - &t * &t) / &d, (&t + &t) / d)
        }
    };
    let mut from = a.clone();
    let mut out = Vec::with_capacity(count);
    for k in 1..=count {
        p = [
            &p[0] * &cosine - &p[1] * &sine,
            &p[0] * &sine + &p[1] * &cosine,
        ];
        let mut to = [&c[0] + &p[0], &c[1] + &p[1]];
        if k == count {
            let end = b.unwrap_or(a);
            let miss = sub(&to, end);
            if dot(&miss, &miss) > allowed {
                return Err("sketch arc ends are not on one circle");
            }
            to = end.clone();
        }
        let mut piece = Curve::arc(&from, &to, c, relative).ok_or(degenerate)?;
        piece.continued = [b.is_none() || k > 1, b.is_none() || k < count];
        out.push(piece);
        from = to;
    }
    Ok(out)
}

fn circle(center: &Point, radius: &Q, relative: &Q) -> Text<Vec<Curve>> {
    if !radius.is_positive() {
        return Err("source radius must be positive");
    }
    arc(
        &[&center[0] + radius, center[1].clone()],
        None,
        center,
        relative,
    )
}

fn line(a: &Point, b: &Point, relative: &Q) -> Text<Curve> {
    Curve::line(a, b, relative).ok_or("zero-length source line")
}

/// One sketch curve that is not a circle, in the direction of the loop.
fn open_curve(
    curve: &Json,
    points: [&Point; 3],
    backwards: bool,
    relative: &Q,
) -> Text<Vec<Curve>> {
    let [a, b, c] = points;
    let mut curves = match curve.field("type")?.text()? {
        "line" => vec![line(a, b, relative)?],
        _ => arc(a, Some(b), c, relative)?,
    };
    if backwards {
        curves.reverse();
        for c in &mut curves {
            c.net.reverse();
        }
    }
    Ok(curves)
}

/// Closed loops of the curves that are not construction geometry.
fn sketch_loops(sketch: &Json, relative: &Q) -> Text<Vec<Vec<Curve>>> {
    allowed(sketch, &["points", "curves", "constraints", "counters"])?;
    let points = sketch.field("points")?.items()?;
    let points: Vec<Point> = points
        .iter()
        .map(|p| numbers::<2>(p.field("pos")?))
        .collect::<Text<_>>()?;
    let at = |i: usize| points.get(i).ok_or("unknown sketch point");
    let index = |curve: &Json, key: &str| curve.field(key)?.number::<usize>();
    let mut left = Vec::new();
    let mut out = Vec::new();
    for curve in sketch.field("curves")?.items()? {
        let kind = curve.field("type")?.text()?;
        curve.keys(match kind {
            "circle" => &["id", "type", "construction", "c", "r"],
            "line" => &["id", "type", "construction", "a", "b"],
            "arc" => &["id", "type", "construction", "a", "b", "c"],
            _ => return Err("unsupported sketch curve"),
        })?;
        if curve.field("construction")?.bool()? {
            continue;
        }
        if kind == "circle" {
            let radius = number(curve.field("r")?)?;
            out.push(circle(at(index(curve, "c")?)?, &radius, relative)?);
        } else {
            left.push((index(curve, "a")?, index(curve, "b")?, curve));
        }
    }
    while !left.is_empty() {
        let (start, mut end, _) = left[0];
        let mut next = 0;
        let mut curves = Vec::new();
        loop {
            let (a, b, curve) = left.remove(next);
            // The first curve gives the direction of the loop.
            let backwards = !curves.is_empty() && a != end;
            end = if backwards { a } else { b };
            let centre = curve.field("c").map_or(Ok(a), |c| c.number::<usize>())?;
            curves.extend(open_curve(
                curve,
                [at(a)?, at(b)?, at(centre)?],
                backwards,
                relative,
            )?);
            if end == start {
                break;
            }
            let mut joined = (0..left.len()).filter(|&k| left[k].0 == end || left[k].1 == end);
            next = joined.next().ok_or("open sketch loop")?;
            if joined.next().is_some() {
                return Err("sketch point joins more than two curves");
            }
        }
        out.push(curves);
    }
    Ok(out)
}

/// Base height, height and loops of a feature that makes a solid.
type Solid = (Q, Q, Vec<Vec<Curve>>);

fn primitive(f: &Json, relative: &Q) -> Text<Solid> {
    let height = number(f.field("height")?)?;
    if f.field("type")?.text()? == "box" {
        feature_fields(f, &["corner", "length", "width", "height"])?;
        let [x, y, z] = numbers::<3>(f.field("corner")?)?;
        let x1 = &x + number(f.field("length")?)?;
        let y1 = &y + number(f.field("width")?)?;
        let p = [
            [x.clone(), y.clone()],
            [x1.clone(), y],
            [x1, y1.clone()],
            [x, y1],
        ];
        let sides = (0..4).map(|i| line(&p[i], &p[(i + 1) % 4], relative));
        return Ok((z, height, vec![sides.collect::<Text<_>>()?]));
    }
    feature_fields(f, &["base", "axis", "radius", "height"])?;
    if numbers::<3>(f.field("axis")?)? != [Q::zero(), Q::zero(), Q::one()] {
        return Err("unsupported cylinder axis");
    }
    let [x, y, z] = numbers::<3>(f.field("base")?)?;
    let radius = number(f.field("radius")?)?;
    Ok((z, height, vec![circle(&[x, y], &radius, relative)?]))
}

/// A positive extrusion of all the profiles of a sketch.
fn extrusion(f: &Json, sketches: &BTreeMap<String, (Q, Vec<Vec<Curve>>)>) -> Text<Solid> {
    feature_fields(f, &["sketch", "profiles", "extent"])?;
    let (profiles, extent) = (f.field("profiles")?, f.field("extent")?);
    profiles.keys(&["type"])?;
    extent.keys(&["convention", "direction", "distance"])?;
    if profiles.field("type")?.text()? != "all"
        || extent.field("convention")?.text()? != "total_distance"
        || extent.field("direction")?.text()? != "positive"
    {
        return Err("unsupported extrusion");
    }
    let id = f.field("sketch")?.to_string();
    let (base, loops) = sketches.get(&id).ok_or("unknown sketch")?;
    Ok((
        base.clone(),
        number(extent.field("distance")?)?,
        loops.clone(),
    ))
}

fn features(document: &Json) -> Text<Vec<&Json>> {
    let mut out = Vec::new();
    for command in document.field("script")?.field("commands")?.items()? {
        command.keys(&["command", "params"])?;
        command.field("params")?.keys(&["feature"])?;
        if command.field("command")?.text()? != "timeline.add" {
            return Err("unsupported history command");
        }
        let f = command.field("params")?.field("feature")?;
        if !optional(f, "suppressed").map_or(Ok(false), Json::bool)? {
            out.push(f);
        }
    }
    Ok(out)
}

pub(super) fn read(document: &Json, relative: Q) -> Result<PlaneHistory> {
    let mut history = PlaneHistory {
        operations: Vec::new(),
        curves: Vec::new(),
        loops: Vec::new(),
        relative: relative.clone(),
    };
    let mut body: Option<&Json> = None;
    let mut sketches = BTreeMap::new();
    for f in features(document)? {
        let (base, height, loops) = match f.field("type")?.text()? {
            "sketch" => {
                feature_fields(f, &["plane", "sketch"])?;
                let base = plane_height(f.field("plane")?)?;
                let loops = sketch_loops(f.field("sketch")?, &relative)?;
                sketches.insert(f.field("id")?.to_string(), (base, loops));
                continue;
            }
            "box" | "cylinder" => primitive(f, &relative)?,
            "extrude" => extrusion(f, &sketches)?,
            _ => return Err("unsupported history feature".into()),
        };
        if !height.is_positive() {
            return Err("source height must be positive".into());
        }
        let adds = match (f.field("operation")?.text()?, history.operations.is_empty()) {
            ("new_body", true) | ("join", false) => true,
            ("cut", false) => false,
            _ => return Err("unsupported body operation".into()),
        };
        // One body only: a feature that names another one is not read.
        if let Some(names) = optional(f, "body_names") {
            if *body.get_or_insert(names) != names || names.items()?.len() != 1 {
                return Err("more than one body".into());
            }
        }
        let loops = history.add_profile(loops)?;
        history.operations.push(Operation {
            adds,
            heights: [base.clone(), base + height],
            loops,
        });
    }
    Ok(history)
}
