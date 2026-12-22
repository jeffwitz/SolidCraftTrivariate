//! A station design is the entire definition, never an editable ring prefix.
use super::*;
use crate::{nurbs_body::codec::parse_ratio, stations::recipe};

pub(super) const CONTEXT: &str = "compiled-station-solid:closed-spans";
type Outcome<T> = std::result::Result<T, String>;

// A dimensional edit cannot reorder operations, rebind an entity, exchange
// law types or change the number of authored sections or segments.
fn same_definition(a: &Json, b: &Json) -> bool {
    match (a, b) {
        (Json::Number(_), Json::Number(_)) => true,
        (Json::Object(x), Json::Object(y)) => {
            x.len() == y.len()
                && x.iter().all(|(k, v)| {
                    y.get(k).is_some_and(|w| {
                        if matches!(k.as_str(), "shift" | "axis") {
                            v == w
                        } else {
                            same_definition(v, w)
                        }
                    })
                })
        }
        (Json::Array(x), Json::Array(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(v, w)| same_definition(v, w))
        }
        _ => a == b,
    }
}

fn compatible(a: &NurbsBody, b: &NurbsBody) -> bool {
    a.parents.len() == b.parents.len()
        && a.parents.iter().zip(&b.parents).all(|(p, q)| {
            p.id == q.id && p.shape == q.shape && p.degrees == q.degrees && p.knots == q.knots
        })
        && a.interfaces == b.interfaces
        && a.boundary_regions == b.boundary_regions
        && a.embedded_edges == b.embedded_edges
}

impl NativeFeature {
    pub fn compile_station(uuid: String, design: Json) -> Outcome<Self> {
        if uuid.trim().is_empty() {
            return Err("empty station identity".into());
        }
        let (body, report) = recipe::compile(&design)?;
        Self::station_revision(uuid, design, body, report)
    }

    fn station_revision(
        uuid: String,
        design: Json,
        body: NurbsBody,
        report: Json,
    ) -> Outcome<Self> {
        let mut section = SectionHistory::definition(design, false);
        section.station = Some(report);
        Ok(Self {
            uuid,
            section,
            history: NativeHistory::new(body)?,
        })
    }

    pub fn station_report(&self) -> Option<&Json> {
        self.section.station.as_ref()
    }

    pub(super) fn read_station(value: &Json) -> Result<Self> {
        let feature = Self::compile_station(
            value.field("uuid")?.text()?.into(),
            value.field("section")?.field("base")?.clone(),
        )
        .map_err(|_| "station definition did not recompile")?;
        if &feature.to_json() != value {
            return Err("station revision does not reproduce the complete feature");
        }
        Ok(feature)
    }

    /// Commit only when the replacement reproduces all semantic ownership,
    /// partial joins and span structure. No alternate engine or new topology.
    pub fn edit_station(&mut self, mut design: Json) -> Outcome<()> {
        if self.station_report().is_none()
            || !same_definition(
                self.section.base_recipe().field("law")?,
                design.field("law")?,
            )
        {
            return Err("station edit changes definition structure".into());
        }
        let next = if design.field("law")?.field("kind")?.text()? == "extrusion" {
            // NativeFeature is private and can only be constructed or fully
            // replayed. Never use a count from the body supplied to read_station.
            let old = self.body().parents.first().ok_or("empty station body")?;
            let (body, report) = recipe::edit_line(&mut design, old.shape[2] - 1)?;
            Self::station_revision(self.uuid.clone(), design, body, report)?
        } else {
            Self::compile_station(self.uuid.clone(), design)?
        };
        if !compatible(self.body(), next.body()) {
            return Err("station edit changes topology or face ownership".into());
        }
        *self = next;
        Ok(())
    }

    /// Exact presentation only. Remove internal transport subdivisions, not
    /// design breaks, on a private copy. Keep the saved local spans and their
    /// quality proof unchanged. Other feature types retain their normal view.
    pub fn export_feature_step(&self) -> Outcome<String> {
        let Some(report) = self.station_report() else {
            return self.body().export_step_split_edges();
        };
        let clock = report
            .field("segment_knots")?
            .items()?
            .iter()
            .map(parse_ratio)
            .collect::<Result<Vec<_>>>()?;
        let mut view = self.body().clone();
        for p in &mut view.parents {
            let mut knots = p.knots[2].clone();
            knots.dedup();
            for k in knots {
                if clock.binary_search_by(|t| t.cmp_value(&k)).is_err() {
                    *p = p
                        .remove_knot(2, k, 0)
                        .map_err(|_| "station STEP exact knot removal failed")?;
                }
            }
        }
        view.validate_structure()?;
        view.export_step_split_edges()
    }
}
