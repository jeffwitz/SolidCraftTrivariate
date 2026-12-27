//! Resolve one terminal, constant-radius SolidCraft fillet by persistent
//! incident operation names. The host must still check the final solid.
use super::floor_round::round_floor;
use crate::{
    constraint_system::Ratio, curved_skeleton::decimal, json::Json, nurbs_body::WideNurbsBody,
    nurbs_volume::stored_ratio,
};
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, &'static str>;

pub struct FloorRound {
    owners: BTreeSet<String>,
    operation: String,
    radius: Ratio,
}

impl FloorRound {
    /// Split off the final edit without changing the saved timeline.
    pub fn split(history: &Json) -> Result<Option<(Json, Self)>> {
        let Ok(commands) = history
            .field("script")
            .and_then(|s| s.field("commands"))
            .and_then(Json::items)
        else {
            return Ok(None);
        };
        let Some(last) = commands.last() else {
            return Ok(None);
        };
        let Ok(feature) = last.field("params").and_then(|p| p.field("feature")) else {
            return Ok(None);
        };
        if feature.field("type").and_then(Json::text) != Ok("fillet") {
            return Ok(None);
        }
        if last.field("command")?.text()? != "timeline.add"
            || feature.field("suppressed")?.bool()?
            || feature.field("turn")?.text()? != "auto"
            || feature.field("overflow")?.text()? != "keep_edges"
        {
            return Err("expected one active automatic floor fillet");
        }
        let [edge] = feature.field("edge_names")?.items()? else {
            return Err("select one named edge on a smooth floor loop");
        };
        let (a, b) = edge
            .text()?
            .split_once('|')
            .ok_or("missing incident face names")?;
        let mut owners = BTreeSet::new();
        for face in [a, b] {
            let id = face
                .strip_prefix('F')
                .and_then(|s| s.split_once(':'))
                .and_then(|(id, _)| id.parse::<u64>().ok())
                .ok_or("missing incident operation")?;
            owners.insert(format!("feature-{id}"));
        }
        let op = feature.field("id")?.number::<u64>()?;
        let token = feature.field("radius")?.text()?.trim();
        let mm = token.strip_suffix("mm").unwrap_or(token).trim();
        if mm.len() > 64 {
            return Err("expected a literal radius in mm");
        }
        let radius = stored_ratio(decimal(&Json::Number(mm.into()))?)
            .map_err(|_| "unrepresentable radius")?;
        let mut raw = history.clone();
        let Json::Object(ref mut obj) = raw else {
            return Err("expected timeline");
        };
        let Some(Json::Object(script)) = obj.get_mut("script") else {
            return Err("missing script");
        };
        script.insert(
            "commands".into(),
            Json::Array(commands[..commands.len() - 1].to_vec()),
        );
        obj.insert(
            "steps".into(),
            Json::Number((commands.len() - 1).to_string()),
        );
        Ok(Some((
            raw,
            Self {
                owners,
                operation: format!("feature-{op}"),
                radius,
            },
        )))
    }
    pub fn apply(&self, body: &WideNurbsBody) -> Result<WideNurbsBody> {
        let mut floors = BTreeSet::new();
        for w in &body.boundary_regions {
            if w.region.axis != 2 || !w.region.upper {
                continue;
            }
            let owner = |op: &String| {
                w.lineage.field("operation_id").and_then(Json::text) == Ok(op.as_str())
                    || w.lineage
                        .field("operation_ids")
                        .and_then(Json::items)
                        .is_ok_and(|v| v.iter().any(|id| id.text() == Ok(op.as_str())))
            };
            if self.owners.iter().all(owner) {
                floors.insert(&w.feature);
            }
        }
        if floors.len() != 1 {
            return Err("edge must identify a unique native floor");
        }
        round_floor(
            body,
            floors.first().ok_or("missing floor")?,
            &self.operation,
            self.radius,
        )
    }
}
