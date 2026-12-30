//! Exact, right-handed coordinate permutations for a common tool direction.
//! Boxes impose no preferred axis. A sketch keeps the original XY contract.
use super::*;
use crate::nurbs_body::WideNurbsBody;
pub(super) const MIXED: &str = "crossing tool axes need a spatial intersection";

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct ColumnFrame {
    shift: usize,
}

impl ColumnFrame {
    /// Pick one axis from the entire history, then express the construction
    /// in that frame. Keep the saved script, feature identifiers and numeric
    /// tokens intact. The regular reader still checks every command.
    pub fn align(input: &Json) -> Result<(Self, Json)> {
        let commands = input
            .field("script")
            .unwrap_or(input)
            .field("commands")?
            .items()?;
        // Decide on the complete list before enforcing the unit-axis
        // restriction of the column reader. Drill order is immaterial.
        for c in commands {
            if let Ok(f) = c.field("params").and_then(|p| p.field("feature")) {
                if f.field("suppressed").and_then(Json::bool) != Ok(true)
                    && f.field("type").and_then(Json::text) == Ok("cylinder")
                    && separated::oblique::tilted(c)?
                {
                    return Err(MIXED);
                }
            }
        }
        let mut direction = None;
        let mut columnar = true;
        for c in commands {
            let Ok(f) = c.field("params").and_then(|p| p.field("feature")) else {
                continue;
            };
            if f.field("suppressed").and_then(Json::bool) == Ok(true) {
                continue;
            }
            match f.field("type")?.text()? {
                "box" => (),
                "cylinder" => {
                    let a = axis_components(f.field("axis")?)?;
                    let i = a
                        .iter()
                        .position(|v| v.abs().is_one())
                        .ok_or("expected signed coordinate axis")?;
                    if a.iter().enumerate().any(|(j, x)| i != j && !x.is_zero()) {
                        return Err("oblique cylinder needs a spatial intersection");
                    }
                    if direction.replace(i).is_some_and(|j| i != j) {
                        return Err(MIXED);
                    }
                }
                _ => columnar = false,
            }
        }
        let frame = Self {
            shift: (direction.unwrap_or(2) + 1) % 3,
        };
        let mut local = input.clone();
        if frame.shift != 0 {
            if !columnar {
                return Err("transverse frame requires box and parallel cylinder features");
            }
            let script = if input.field("script").is_ok() {
                child(&mut local, "script")?
            } else {
                &mut local
            };
            for command in array(child(script, "commands")?)? {
                let feature = child(child(command, "params")?, "feature")?;
                if feature.field("suppressed").and_then(Json::bool) != Ok(true) {
                    frame.rotate_feature(feature)?;
                }
            }
        }
        Ok((frame, local))
    }

    fn rotate_feature(self, f: &mut Json) -> Result<()> {
        let rotate = |a: &mut Json| -> Result<()> {
            let v = array(a)?;
            if v.len() != 3 {
                return Err("expected three frame coordinates");
            }
            v.rotate_left(self.shift);
            Ok(())
        };
        match f.field("type")?.text()? {
            "box" => {
                rotate(child(f, "corner")?)?;
                let keys = ["length", "width", "height"];
                let mut dims = [
                    f.field(keys[0])?.clone(),
                    f.field(keys[1])?.clone(),
                    f.field(keys[2])?.clone(),
                ];
                dims.rotate_left(self.shift);
                for (key, value) in keys.into_iter().zip(dims) {
                    *child(f, key)? = value;
                }
                Ok(())
            }
            "cylinder" => {
                rotate(child(f, "base")?)?;
                rotate(child(f, "axis")?)
            }
            _ => Err("unsupported feature in transverse frame"),
        }
    }

    /// Convert external geometric witnesses before matching local seams.
    pub fn local<T>(self, mut world: [T; 3]) -> [T; 3] {
        world.rotate_left(self.shift);
        world
    }

    /// Restore the original world frame before any physical evaluation.
    /// The homogeneous weight and the parent parameter axes never change.
    pub fn restore(self, body: &mut WideNurbsBody) {
        if self.shift != 0 {
            for p in &mut body.parents {
                for h in &mut p.controls {
                    h[..3].rotate_right(self.shift)
                }
            }
        }
    }
}

pub(super) fn child<'a>(v: &'a mut Json, k: &str) -> Result<&'a mut Json> {
    fields(v)?
        .get_mut(k)
        .ok_or("incomplete command in transverse frame")
}

/// A tool entering a named stock face also has a sign. Reflections
/// always come in a combination with determinant one. Use the original
/// profile reader on an ephemeral script, never on a modified source.
pub(crate) struct BoxSection {
    pub(crate) order: [usize; 3],
    pub(crate) flip: [bool; 3],
}
impl BoxSection {
    pub(crate) fn read(input: &Json) -> Option<Self> {
        let (order, flip) = separated::box_basis(input)?;
        (order != [0, 1, 2] || flip != [false; 3]).then_some(Self { order, flip })
    }

    pub(crate) fn replay(&self, input: &Json) -> Result<Json> {
        let mut local = input.clone();
        let script = if input.field("script").is_ok() {
            child(&mut local, "script")?
        } else {
            &mut local
        };
        let keys = ["length", "width", "height"];
        for command in array(child(script, "commands")?)? {
            let f = child(child(command, "params")?, "feature")?;
            if f.field("suppressed").and_then(Json::bool) == Ok(true) {
                continue;
            }
            let [a, b, c] = f.field("corner")?.items()? else {
                return Err("expected box corner");
            };
            let mut corners = [a.clone(), b.clone(), c.clone()];
            let sizes = [
                f.field(keys[0])?.clone(),
                f.field(keys[1])?.clone(),
                f.field(keys[2])?.clone(),
            ];
            for (i, &world) in self.order.iter().enumerate() {
                *child(f, keys[i])? = sizes[world].clone();
                if self.flip[i] {
                    let lo = raw_literal(&corners[world])?;
                    let width = raw_literal(&sizes[world])?;
                    let exact = crate::exact::finite_decimal::render(&(-lo - width))
                        .ok_or("nondecimal signed extent")?;
                    corners[world] = Json::Number(exact);
                }
            }
            *child(f, "corner")? = Json::Array(self.order.map(|j| corners[j].clone()).to_vec());
        }
        Ok(local)
    }

    pub(crate) fn restore(&self, body: &mut WideNurbsBody) -> Option<()> {
        for parent in &mut body.parents {
            for h in &mut parent.controls {
                let local = *h;
                for (i, &world) in self.order.iter().enumerate() {
                    h[world] = if self.flip[i] {
                        local[i].checked_neg()?
                    } else {
                        local[i]
                    };
                }
            }
        }
        Some(())
    }
}
