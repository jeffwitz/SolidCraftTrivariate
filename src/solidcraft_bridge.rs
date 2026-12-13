//! Translate the supported SolidCraft command history into an audited bracket recipe.
//! Geometry is recognized from command semantics. Unrecognized geometric parameters
//! are rejected before any native model is adopted.
use crate::{
    interchange,
    json::{object, Json},
};

/// Validate the exact SolidCraft history releases admitted by the importers.
/// Returns true for admitted releases with the additional feature flag.
pub(crate) fn validate_history_metadata(script: &Json) -> Result<(bool, bool), &'static str> {
    script.keys(&["about", "commands"])?;
    let about = script.field("about")?;
    about.keys(&["design", "format", "replay", "version"])?;
    let pair = (
        about.field("format")?.text()?,
        about.field("version")?.text()?,
    );
    let (newer, profile_sides) = match pair {
        ("solidcraft/66", "0.48.1") => (false, false),
        ("solidcraft/74", "0.51.2") => (true, false),
        ("solidcraft/75", "0.52.0") | ("solidcraft/90", "0.63.0") => (true, true),
        _ => return Err("unsupported SolidCraft history metadata"),
    };
    if about.field("design")?.text()?.is_empty() || about.field("replay")?.text()?.is_empty() {
        return Err("unsupported SolidCraft history metadata");
    }
    Ok((newer, profile_sides))
}

/// SolidCraft 0.63 can retain the requested names alongside the resolved
/// ones. Only remove that redundant metadata when identity is unambiguous.
/// Call after validating the exact host release pair.
pub(crate) fn extrusion_fields<'a>(
    script: &Json,
    feature: &'a Json,
) -> Result<std::borrow::Cow<'a, Json>, &'static str> {
    use std::borrow::Cow;
    let Ok(requested) = feature.field("requested_body_names") else {
        return Ok(Cow::Borrowed(feature));
    };
    if script.field("about")?.field("format")?.text()? != "solidcraft/90"
        || requested != feature.field("body_names")?
    {
        return Err("unsupported or ambiguous SolidCraft body names");
    }
    let Json::Object(mut fields) = feature.clone() else {
        return Err("expected extrusion object");
    };
    fields.remove("requested_body_names");
    Ok(Cow::Owned(Json::Object(fields)))
}

/// Validate a feature's exact keys, allowing only the known ordering flag.
pub(crate) fn feature_keys(
    feature: &Json,
    required: &[&str],
    newer: bool,
) -> Result<(), &'static str> {
    if !newer {
        return feature.keys(required);
    }
    let Json::Object(fields) = feature else {
        return Err("expected JSON object");
    };
    if fields
        .keys()
        .any(|key| !required.contains(&key.as_str()) && key != "least_face_piece_order")
        || required.iter().any(|key| !fields.contains_key(*key))
    {
        return Err("unexpected JSON object keys");
    }
    if let Some(flag) = fields.get("least_face_piece_order") {
        if flag != &Json::Bool(true) {
            return Err("unsupported SolidCraft feature option");
        }
    }
    Ok(())
}

/// Validate the directed side records added to SolidCraft 0.52 extrusion selections.
pub(crate) fn validate_profile_side_records(
    profiles: &Json,
    profile_sides: bool,
) -> Result<(), &'static str> {
    if !profile_sides {
        profiles.keys(&["loops", "type"])?;
        return Ok(());
    }
    if profiles.field("sides").is_err() {
        // SolidCraft 0.52 omits the side array for its default left-side selection.
        profiles.keys(&["loops", "type"])?;
        return Ok(());
    }
    profiles.keys(&["loops", "sides", "type"])?;
    let loops = profiles.field("loops")?.items()?;
    let sides = profiles.field("sides")?.items()?;
    if loops.len() != sides.len() {
        return Err("SolidCraft profile side selections differ from loops");
    }
    for (loop_ids, loop_sides) in loops.iter().zip(sides) {
        let loop_ids = loop_ids.items()?;
        let loop_sides = loop_sides.items()?;
        if loop_ids.is_empty() || loop_ids.len() != loop_sides.len() {
            return Err("SolidCraft profile side selections differ from loops");
        }
        let mut expected = std::collections::BTreeSet::new();
        for curve in loop_ids {
            if !expected.insert(curve.text()?) {
                return Err("duplicate SolidCraft selected profile curve");
            }
        }
        let mut found = std::collections::BTreeSet::new();
        for side in loop_sides {
            side.keys(&["curve", "side"])?;
            let curve = side.field("curve")?.text()?;
            if side.field("side")?.text()? != "left"
                || !expected.contains(curve)
                || !found.insert(curve)
            {
                return Err("unsupported SolidCraft selected profile side");
            }
        }
        if found != expected {
            return Err("SolidCraft profile side selections differ from loops");
        }
    }
    Ok(())
}

/// Convert a decimal JSON token to integral eighths of a millimeter, without a
/// floating-point comparison or rounding onto the supported parameter lattice.
fn eighths(x: &Json) -> Result<i64, &'static str> {
    let Json::Number(s) = x else {
        return Err("expected literal SolidCraft length");
    };
    let (mantissa, exp) = match s.split_once(['e', 'E']) {
        Some((m, e)) => (m, e.parse::<i32>().map_err(|_| "SolidCraft numeric range")?),
        None => (s.as_str(), 0),
    };
    let negative = mantissa.starts_with('-');
    let m = mantissa.trim_start_matches('-');
    let (whole, frac) = m.split_once('.').unwrap_or((m, ""));
    let mut digits = format!("{whole}{frac}");
    if digits.bytes().all(|b| b == b'0') {
        return Ok(0);
    }
    let mut power = exp
        .checked_sub(i32::try_from(frac.len()).map_err(|_| "SolidCraft numeric range")?)
        .ok_or("SolidCraft numeric range")?;
    while digits.ends_with('0') {
        digits.pop();
        power = power.checked_add(1).ok_or("SolidCraft numeric range")?;
    }
    let value = digits
        .parse::<i128>()
        .ok()
        .and_then(|x| x.checked_mul(8))
        .ok_or("SolidCraft numeric range")?;
    let scale = 10_i128
        .checked_pow(power.unsigned_abs())
        .ok_or("SolidCraft numeric range")?;
    let value = if power >= 0 {
        value.checked_mul(scale).ok_or("SolidCraft numeric range")?
    } else {
        if value % scale != 0 {
            return Err("SolidCraft length is outside the eighth-millimeter lattice");
        }
        value / scale
    };
    i64::try_from(if negative { -value } else { value }).map_err(|_| "SolidCraft numeric range")
}
fn vector<const N: usize>(x: &Json) -> Result<[i64; N], &'static str> {
    x.items()?
        .iter()
        .map(eighths)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "SolidCraft vector length")
}
fn command<'a>(x: &'a Json, expected: &str) -> Result<&'a Json, &'static str> {
    x.keys(&["command", "params"])?;
    if x.field("command")?.text()? != expected {
        return Err("unsupported SolidCraft operation sequence");
    }
    x.field("params")
}
fn named(params: &Json, required: &[&str], name: &str) -> Result<(), &'static str> {
    if let Ok(v) = params.field(name) {
        let _ = v.text()?;
        let mut keys = required.to_vec();
        keys.push(name);
        params.keys(&keys)
    } else {
        params.keys(required)
    }
}

/// Accept the seven-command, extruded L bracket with independent through holes.
/// The two holes commute because their material cuts are strictly disjoint.
pub fn bracket_recipe(script: &Json) -> Result<Json, &'static str> {
    script.keys(&["commands"])?;
    let [create, poly, finish, extrude, fillet, h1, h2] = script.field("commands")?.items()? else {
        return Err("unsupported SolidCraft history length");
    };
    let sketch = command(create, "sketch.create")?;
    named(sketch, &["plane"], "name")?;
    if sketch.field("plane")?.text()? != "XY" {
        return Err("unsupported SolidCraft sketch plane");
    }
    let poly = command(poly, "sketch.line")?;
    poly.keys(&["closed", "points"])?;
    if poly.field("closed")? != &Json::Bool(true) {
        return Err("SolidCraft bracket requires a closed contour");
    }
    let vertices = poly
        .field("points")?
        .items()?
        .iter()
        .map(vector::<2>)
        .collect::<Result<Vec<_>, _>>()?;
    let expected = [[0, 0], [60, 0], [60, 8], [8, 8], [8, 50], [0, 50]].map(|p| p.map(|x| 8 * x));
    if vertices.len() != 6 || !(0..6).any(|k| (0..6).all(|j| vertices[j] == expected[(j + k) % 6]))
    {
        return Err("unrecognized SolidCraft bracket contour");
    }
    command(finish, "sketch.finish")?.keys(&[])?;
    let extrude = command(extrude, "solid.extrude")?;
    named(extrude, &["distance"], "body_name")?;
    if eighths(extrude.field("distance")?)? != 320 {
        return Err("unsupported SolidCraft bracket extrusion");
    }
    let f = command(fillet, "solid.fillet")?;
    f.keys(&["edges", "radius"])?;
    let [edge] = f.field("edges")?.items()? else {
        return Err("unsupported SolidCraft fillet selection");
    };
    if eighths(f.field("radius")?)? != 48 || vector(edge)? != [64, 64, 160] {
        return Err("unsupported SolidCraft fillet");
    }
    let mut radii = [None; 2];
    for h in [h1, h2] {
        let h = command(h, "solid.hole")?;
        h.keys(&["position", "diameter"])?;
        let index = match vector(h.field("position")?)? {
            [320, 64, 160] => 0,
            [64, 256, 160] => 1,
            _ => return Err("unsupported SolidCraft through-hole support"),
        };
        // Radius in sixteenths equals diameter in eighths.
        let ticks = eighths(h.field("diameter")?)?;
        if !(40..=80).contains(&ticks) {
            return Err("SolidCraft through-hole radius outside bracket domain");
        }
        if radii[index].replace(ticks).is_some() {
            return Err("duplicate SolidCraft through-hole support");
        }
    }
    Ok(object([
        ("family", Json::String("parameterized_bracket_v1".into())),
        (
            "radii_sixteenths_mm",
            Json::Array(
                radii
                    .into_iter()
                    .map(|x| {
                        x.map(|n| Json::Number(n.to_string()))
                            .ok_or("missing SolidCraft through-hole")
                    })
                    .collect::<Result<_, _>>()?,
            ),
        ),
    ]))
}
/// Translate, construct, and independently audit before returning the native state.
pub fn import_script(script: &Json) -> Result<Json, &'static str> {
    if script.field("about").is_ok() {
        let first = script
            .field("commands")?
            .items()?
            .first()
            .ok_or("empty SolidCraft timeline")?;
        let first_type = first
            .field("params")?
            .field("feature")?
            .field("type")?
            .text()?;
        match first_type {
            "box" => {
                let commands = script.field("commands")?.items()?;
                let second_type = commands
                    .get(1)
                    .and_then(|step| step.field("params").ok())
                    .and_then(|params| params.field("feature").ok())
                    .and_then(|feature| feature.field("type").ok())
                    .and_then(|value| value.text().ok());
                if commands.len() == 2 && second_type == Some("hole") {
                    let feature = commands[1].field("params")?.field("feature")?;
                    if feature.field("hole")?.field("type").and_then(Json::text)
                        == Ok("counterbore")
                    {
                        return crate::solidcraft_counterbore::import_counterbore_timeline(script);
                    }
                    return crate::solidcraft_blind_bore::import_blind_bore_timeline(script);
                }
                return crate::solidcraft_box_timeline::import_box_timeline(script);
            }
            "sketch" => {
                let commands = script.field("commands")?.items()?;
                let second_type = commands
                    .get(1)
                    .and_then(|step| step.field("params").ok())
                    .and_then(|params| params.field("feature").ok())
                    .and_then(|feature| feature.field("type").ok())
                    .and_then(|value| value.text().ok());
                if commands.len() == 2 && second_type == Some("extrude") {
                    let feature = first.field("params")?.field("feature")?;
                    let plane = feature.field("plane")?;
                    if plane.field("type").and_then(Json::text) != Ok("origin")
                        || plane.field("name").and_then(Json::text) != Ok("XY")
                    {
                        return crate::solidcraft_oriented_plane::import_oriented_plane_timeline(
                            script,
                        );
                    }
                    let sketch = feature.field("sketch")?;
                    if sketch
                        .field("curves")?
                        .items()?
                        .iter()
                        .any(|curve| curve.field("type").and_then(Json::text) == Ok("circle"))
                    {
                        return crate::solidcraft_circular_polygon::import_circular_polygon_timeline(script);
                    }
                    return crate::solidcraft_polygon::import_polygon_timeline(script);
                }
            }
            _ => {}
        }
        return crate::solidcraft_timeline::translate_timeline(script);
    }
    let first = script
        .field("commands")?
        .items()?
        .first()
        .ok_or("empty SolidCraft script")?;
    if first.field("command")?.text()? == "solid.box"
        && script
            .field("commands")?
            .items()?
            .get(1)
            .and_then(|step| step.field("command").ok())
            .and_then(|command| command.text().ok())
            == Some("solid.hole")
    {
        let commands = script.field("commands")?.items()?;
        if commands.len() == 2
            && commands[1]
                .field("params")?
                .field("type")
                .and_then(Json::text)
                == Ok("counterbore")
        {
            return crate::solidcraft_counterbore::import_counterbore_direct(script);
        }
        return crate::solidcraft_blind_bore::import_blind_bore_direct(script);
    }
    if first.field("command")?.text()? == "solid.box" {
        return crate::solidcraft_boxes::import_boxes(script);
    }
    let candidate = interchange::build(&bracket_recipe(script)?)?;
    if interchange::audit(&candidate)?.field("status")?.text()? != "valid" {
        return Err("SolidCraft candidate failed native audit");
    }
    Ok(candidate)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_decimal_lattice_rejects_hidden_roundoff() {
        for (s, expected) in [
            ("8", 64),
            ("8.0000", 64),
            ("6.375", 51),
            ("6375e-3", 51),
            ("-0.00", 0),
            ("0.625E1", 50),
        ] {
            assert_eq!(eighths(&Json::Number(s.into())).unwrap(), expected);
        }
        for s in ["6.37500000000000000001", "8.1", "1e309", "1e-999"] {
            assert!(eighths(&Json::Number(s.into())).is_err());
        }
    }
}
