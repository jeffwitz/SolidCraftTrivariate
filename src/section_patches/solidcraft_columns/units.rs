//! Exact dimensionless integer input for offline vertex placement.
use super::*;
use num_integer::Integer;

/// SolidCraft may preserve a unit suffix, decimal comma or leading plus
/// after a parameter edit even when the original dimension was a number.
/// Restrict this grammar to physical lengths. No expression evaluation,
/// current display unit, host lookup, or floating conversion is involved.
pub(in crate::section_patches) fn millimetres(value: &Json) -> Result<Q> {
    let Json::String(text) = value else {
        return decimal(value);
    };
    length(text, None)
}

pub(in crate::section_patches) fn finish_size(text: &str) -> Result<Q> {
    // Preserve the history reader's numeric token budget, independently
    // of which unit the dimension editor chose for the suffix.
    length(text, Some(64))
}

fn length(text: &str, max_digits: Option<usize>) -> Result<Q> {
    let token = text.trim();
    let (number, n, d) = [
        ("mm", 1, 1),
        ("cm", 10, 1),
        ("um", 1, 1000),
        ("µm", 1, 1000),
        ("μm", 1, 1000),
        ("nm", 1, 1_000_000),
        ("m", 1000, 1),
        ("in", 127, 5),
        ("ft", 1524, 5),
    ]
    .iter()
    .find_map(|&(unit, n, d)| token.strip_suffix(unit).map(|s| (s.trim_end(), n, d)))
    .unwrap_or((token, 1, 1));
    if max_digits.is_some_and(|budget| number.len() > budget) {
        return Err("expected literal finish size");
    }
    let digits = match number.strip_prefix('+') {
        Some(s) if !s.starts_with('-') => s,
        _ => number,
    };
    let x = decimal(&Json::Number(digits.replace(',', ".")))
        .map_err(|_| "expected a literal length with a supported unit")?;
    Ok(x * Q::new(n.into(), d.into()))
}

fn get<'a>(v: &'a mut Json, k: &str) -> Result<&'a mut Json> {
    fields(v)?.get_mut(k).ok_or("missing dimensional field")
}

// None denotes a length. Directions, identifiers and sketch indices never scale.
fn visit(
    j: &mut Json,
    mut apply: impl FnMut(&mut Json, Option<usize>) -> Result<()>,
) -> Result<()> {
    let script = if j.field("script").is_ok() {
        get(j, "script")?
    } else {
        j
    };
    for cmd in array(get(script, "commands")?)? {
        let f = get(get(cmd, "params")?, "feature")?;
        if f.field("suppressed")?.bool()? {
            continue;
        }
        match f.field("type")?.text()? {
            "box" | "cylinder" => {
                let rect = f.field("type")?.text()? == "box";
                for (i, x) in array(get(f, if rect { "corner" } else { "base" })?)?
                    .iter_mut()
                    .enumerate()
                {
                    if i >= 3 {
                        return Err("expected XYZ");
                    }
                    apply(x, Some(i))?;
                }
                apply(get(f, "height")?, None)?;
                if rect {
                    apply(get(f, "length")?, None)?;
                    apply(get(f, "width")?, None)?;
                } else {
                    apply(get(f, "radius")?, None)?
                }
            }
            "extrude" => apply(get(get(f, "extent")?, "distance")?, None)?,
            "sketch" => {
                let plane = get(f, "plane")?;
                if plane.field("type")?.text()? == "origin" {
                    *plane = object([
                        ("type", string("offset")),
                        ("base", plane.clone()),
                        ("distance", num(0)),
                    ]);
                }
                apply(get(plane, "distance")?, Some(2))?;
                let data = get(f, "sketch")?;
                for p in array(get(data, "points")?)? {
                    for (i, x) in array(get(p, "pos")?)?.iter_mut().enumerate() {
                        if i >= 2 {
                            return Err("expected planar coordinates");
                        }
                        apply(x, Some(i))?
                    }
                }
                for c in array(get(data, "curves")?)? {
                    if c.field("type")?.text()? == "circle" {
                        apply(get(c, "r")?, None)?
                    }
                }
            }
            _ => return Err("unsupported feature in dimensional intake"),
        }
    }
    Ok(())
}

pub(crate) struct Frame {
    pub origin: [Q; 3],
    pub unit: Q,
}

pub(crate) fn normalize(input: &Json) -> Result<(Json, Frame)> {
    let mut data = input.clone();
    let mut base: [Option<Q>; 3] = Default::default();
    let mut unit = Q::zero();
    visit(&mut data, |v, axis| {
        let mut x = raw_literal(v)?;
        if let Some(i) = axis {
            x -= &*base[i].get_or_insert(x.clone());
        }
        unit = Q::new(unit.numer().gcd(x.numer()), unit.denom().lcm(x.denom()));
        Ok(())
    })?;
    if !unit.is_positive() {
        return Err("missing physical scale");
    }
    let origin = base.map(Option::unwrap_or_default);
    visit(&mut data, |v, axis| {
        let mut x = raw_literal(v)?;
        if let Some(i) = axis {
            x -= &origin[i]
        }
        x /= &unit;
        if !x.is_integer() {
            return Err("nonintegral normalized operand");
        }
        *v = num(x.to_integer());
        Ok(())
    })?;
    Ok((data, Frame { origin, unit }))
}
