//! Replay a contiguous suffix of named SolidCraft finishes. Always rebuild
//! the prefix before resolving the faces, leaving the saved recipe immutable.
use super::floor_round::{replay, Finish, Pick};
use crate::{
    curved_skeleton::decimal, json::Json, nurbs_body::WideNurbsBody, nurbs_volume::stored_ratio,
};
use std::collections::BTreeSet;

mod anchors;
mod context;
pub(crate) use context::FirstPass;
mod layers;
mod upright;
type Result<T> = std::result::Result<T, &'static str>;

pub struct FloorRound {
    prefix: Json,
    edits: Vec<(Finish, Vec<Pick>)>,
}

fn point(value: &Json) -> Result<crate::exact::frame::Point3> {
    let [x, y, z] = value.items()? else {
        return Err("invalid edge witness");
    };
    Ok([decimal(x)?, decimal(y)?, decimal(z)?])
}

fn pick(name: &Json, witness: Option<&Json>) -> Result<Pick> {
    let (a, b) = name
        .text()?
        .split_once('|')
        .ok_or("missing incident face names")?;
    let mut owners = BTreeSet::new();
    let mut faces = Vec::new();
    for face in [a, b] {
        let (id, role) = face
            .strip_prefix('F')
            .and_then(|s| s.split_once(':'))
            .ok_or("missing incident operation")?;
        let op = format!(
            "feature-{}",
            id.parse::<u64>()
                .map_err(|_| "invalid incident operation")?
        );
        if role.is_empty() || role.contains('|') {
            return Err("invalid incident face");
        }
        owners.insert(op.clone());
        faces.push((op, role.split('#').next().unwrap_or_default().into()));
    }
    let at = witness.map(point).transpose()?;
    Ok(Pick {
        owners,
        faces,
        at,
        native: None,
    })
}

fn read(history: &Json, feature: &Json, bevel: bool) -> Result<(Finish, Vec<Pick>)> {
    if !bevel
        && (feature.field("turn")?.text()? != "auto"
            || feature.field("overflow")?.text()? != "keep_edges")
    {
        return Err("unsupported floor fillet mode");
    }
    let names = feature.field("edge_names")?.items()?;
    let points = match feature.field("edges") {
        Ok(v) => Some(v.items()?),
        Err(_) => None,
    };
    if names.is_empty() || points.is_some_and(|p| p.len() != names.len()) {
        return Err("expected matching named edges and picks");
    }
    let mut picks: Vec<_> = names
        .iter()
        .enumerate()
        .map(|(i, f)| pick(f, points.map(|p| &p[i])))
        .collect::<Result<_>>()?;
    anchors::restore(history, feature, names, &mut picks);
    let token = feature
        .field(if bevel { "distance" } else { "radius" })?
        .text()?;
    let size = stored_ratio(super::solidcraft_columns::units::finish_size(token)?)
        .map_err(|_| "unrepresentable size")?;
    if size.numerator() <= 0 {
        return Err("expected positive finish size");
    }
    let operation = format!("feature-{}", feature.field("id")?.number::<u64>()?);
    Ok((
        Finish {
            operation,
            size,
            bevel,
        },
        picks,
    ))
}

impl FloorRound {
    pub fn split(history: &Json) -> Result<Option<(Json, Self)>> {
        let Ok(cmds) = history
            .field("script")
            .and_then(|s| s.field("commands"))
            .and_then(Json::items)
        else {
            return Ok(None);
        };
        let mut edits = vec![];
        let mut count = cmds.len();
        let mut seen = BTreeSet::new();
        for cmd in cmds.iter().rev() {
            let Ok(feature) = cmd.field("params").and_then(|p| p.field("feature")) else {
                break;
            };
            if cmd.field("command")?.text()? != "timeline.add" {
                break;
            }
            if feature.field("suppressed").and_then(Json::bool) == Ok(true) {
                count -= 1;
                continue;
            }
            let bevel = match feature.field("type")?.text()? {
                "fillet" => false,
                "chamfer" => true,
                _ => break,
            };
            let edit = read(history, feature, bevel)?;
            if !seen.insert(edit.0.operation.clone()) {
                return Err("reused finish identity");
            }
            edits.push(edit);
            count -= 1;
        }
        if edits.is_empty() {
            return Ok(None);
        }
        for c in &cmds[..count] {
            if let Ok(id) = c
                .field("params")
                .and_then(|v| v.field("feature"))
                .and_then(|v| v.field("id"))
                .and_then(|v| v.number::<u64>())
            {
                if seen.contains(&format!("feature-{id}")) {
                    return Err("reused finish identity");
                }
            }
        }
        edits.reverse();
        let mut raw = history.clone();
        let Json::Object(ref mut obj) = raw else {
            return Err("expected timeline");
        };
        let Some(Json::Object(script)) = obj.get_mut("script") else {
            return Err("missing script");
        };
        script.insert("commands".into(), Json::Array(cmds[..count].to_vec()));
        obj.insert("steps".into(), Json::Number(count.to_string()));
        Ok(Some((raw.clone(), Self { edits, prefix: raw })))
    }
    /// Transform the already verified selections with the same right-handed
    /// permutation as the source.  Box names carry world directions. Cylinder
    /// ends and side roles, operation IDs and parametric references do not.
    pub(crate) fn in_frame(&self, frame: super::solidcraft_columns::ColumnFrame) -> Result<Self> {
        use super::solidcraft_columns::ColumnFrame;
        let (actual, prefix) = ColumnFrame::align(&self.prefix)?;
        if frame != actual {
            return Err("finish and stock have different construction frames");
        }
        Ok(self.rotate(frame.local([0, 1, 2]), [false; 3], prefix))
    }

    /// The original sharp body must match before trying an equivalent
    /// profile in another frame. Failure leaves the ordinary route intact.
    pub(crate) fn box_section(
        &self,
        body: &WideNurbsBody,
    ) -> Option<(super::solidcraft_columns::BoxSection, WideNurbsBody, Self)> {
        use super::{columns::placed_cells_wide, solidcraft_columns::BoxSection};
        let axis = (0..3).find(|&axis| self.profile_edges(axis))?;
        let basis = BoxSection::read(&self.prefix)?;
        if basis.order[2] != axis {
            return None;
        }
        let (original, contacts) = placed_cells_wide(&self.prefix, None).ok()?;
        if &original.body != body || !contacts.is_empty() {
            return None;
        }
        let prefix = basis.replay(&self.prefix).ok()?;
        let (local, contacts) = placed_cells_wide(&prefix, None).ok()?;
        if !contacts.is_empty() {
            return None;
        }
        let edit = self.rotate(basis.order, basis.flip, prefix);
        Some((basis, local.body, edit))
    }

    fn rotate(&self, order: [usize; 3], flip: [bool; 3], prefix: Json) -> Self {
        let mut edits = self.edits.clone();
        for p in edits.iter_mut().flat_map(|(_, picks)| picks) {
            p.at = p.at.take().map(|p| {
                std::array::from_fn(|i| {
                    let q = &p[order[i]];
                    if flip[i] {
                        -q
                    } else {
                        q.clone()
                    }
                })
            });
            for (_, role) in &mut p.faces {
                if let Some((axis, high)) = context::plane(role) {
                    let i = order.iter().position(|a| *a == axis).unwrap();
                    *role = format!(
                        "{}{}",
                        if high ^ flip[i] { '+' } else { '-' },
                        ["x", "y", "z"][i]
                    );
                }
            }
        }
        Self { prefix, edits }
    }
    pub fn apply(&self, body: &WideNurbsBody) -> Result<WideNurbsBody> {
        use crate::edge_ops::rolling::{apply, Request};
        Ok(apply(body, Request::History(self))?.body)
    }
    pub(crate) fn evaluate(&self, body: &WideNurbsBody) -> Result<WideNurbsBody> {
        context::evaluate(self, body)
    }
}
