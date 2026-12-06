//! Edit history of vertical edge treatments on a section (owner decision B:
//! treat the section, then replan; local parent edits later).
//!
//! A history is the base section recipe and the ordered treatments, each
//! naming its corner by the persistent entity identifiers of the two edges
//! that meet there. Every state is rebuilt from the base by replaying the
//! treatments, so replacing or removing a treatment replays the later ones.
//! A refused edit leaves the history unchanged (all edits are tentative
//! until the rebuilt body is a valid ring body).

use super::treatments::{treat_vertex, VertexTreatment};
use crate::edge_ops::{EdgeOperation, RationalMeasure};
use crate::json::{object, Json};
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

/// One treated corner, by the persistent identifiers of its two edges.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TreatmentStep {
    pub contour: String,
    pub first: String,
    pub second: String,
    pub operation: EdgeOperation,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SectionHistory {
    base: Json,
    steps: Vec<TreatmentStep>,
}

impl SectionHistory {
    /// A history on a base recipe that builds a valid ring body.
    pub fn new(base: Json) -> Result<Self> {
        let history = Self {
            base,
            steps: Vec::new(),
        };
        history.body()?;
        Ok(history)
    }

    pub fn steps(&self) -> &[TreatmentStep] {
        &self.steps
    }

    /// The treated recipe: the base with every treatment replayed in order.
    pub fn recipe(&self) -> Result<Json> {
        self.steps.iter().try_fold(self.base.clone(), |recipe, s| {
            treat_vertex(
                &recipe,
                &VertexTreatment {
                    contour: &s.contour,
                    first: &s.first,
                    second: &s.second,
                    operation: s.operation,
                },
            )
        })
    }

    /// The native ring body of the current state.
    pub fn body(&self) -> Result<NurbsBody> {
        let body = super::native_body(&self.recipe()?)?;
        body.validate_structure()?;
        Ok(body)
    }

    /// Apply `edit` to a copy; keep it only if the replayed body is valid.
    fn tentative(
        &mut self,
        edit: impl FnOnce(&mut Vec<TreatmentStep>) -> Result<()>,
    ) -> Result<()> {
        let mut next = self.clone();
        edit(&mut next.steps)?;
        next.body()?;
        *self = next;
        Ok(())
    }

    /// Add a treatment after the existing ones.
    pub fn push(&mut self, step: TreatmentStep) -> Result<()> {
        self.tentative(|steps| {
            steps.push(step);
            Ok(())
        })
    }

    /// Change the operation of treatment `index` and replay the later ones.
    pub fn replace(&mut self, index: usize, operation: EdgeOperation) -> Result<()> {
        self.tentative(|steps| {
            steps
                .get_mut(index)
                .ok_or("section_history_unknown_step")?
                .operation = operation;
            Ok(())
        })
    }

    /// Remove treatment `index` and replay the later ones.
    pub fn remove(&mut self, index: usize) -> Result<()> {
        self.tentative(|steps| {
            if index >= steps.len() {
                return Err("section_history_unknown_step");
            }
            steps.remove(index);
            Ok(())
        })
    }

    pub fn to_json(&self) -> Json {
        let steps = self.steps.iter().map(step_json).collect();
        object([
            ("base", self.base.clone()),
            ("treatments", Json::Array(steps)),
        ])
    }

    /// Reopen a saved history; it must rebuild a valid body.
    pub fn from_json(value: &Json) -> Result<Self> {
        value.keys(&["base", "treatments"])?;
        let steps = value
            .field("treatments")?
            .items()?
            .iter()
            .map(step_from_json)
            .collect::<Result<Vec<_>>>()?;
        let history = Self {
            base: value.field("base")?.clone(),
            steps,
        };
        history.body()?;
        Ok(history)
    }
}

fn measure_json(m: RationalMeasure) -> Json {
    Json::Array(vec![
        Json::Number(m.numerator.to_string()),
        Json::Number(m.denominator.to_string()),
    ])
}

fn measure_from_json(v: &Json) -> Result<RationalMeasure> {
    let pair = v.items()?;
    if pair.len() != 2 {
        return Err("section_history_invalid_measure");
    }
    let (numerator, denominator): (i128, i128) = (pair[0].number()?, pair[1].number()?);
    if numerator <= 0 || denominator <= 0 {
        return Err("section_history_invalid_measure");
    }
    Ok(RationalMeasure {
        numerator,
        denominator,
    })
}

fn step_json(s: &TreatmentStep) -> Json {
    let operation = match s.operation {
        EdgeOperation::Fillet { radius_mm } => object([
            ("kind", Json::String("fillet".into())),
            ("radius_mm", measure_json(radius_mm)),
        ]),
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => object([
            ("kind", Json::String("chamfer".into())),
            ("setback_first_mm", measure_json(setback_first_mm)),
            ("setback_second_mm", measure_json(setback_second_mm)),
        ]),
    };
    object([
        ("contour", Json::String(s.contour.clone())),
        ("first", Json::String(s.first.clone())),
        ("second", Json::String(s.second.clone())),
        ("operation", operation),
    ])
}

fn step_from_json(v: &Json) -> Result<TreatmentStep> {
    v.keys(&["contour", "first", "second", "operation"])?;
    let op = v.field("operation")?;
    let operation = match op.field("kind")?.text()? {
        "fillet" => {
            op.keys(&["kind", "radius_mm"])?;
            EdgeOperation::Fillet {
                radius_mm: measure_from_json(op.field("radius_mm")?)?,
            }
        }
        "chamfer" => {
            op.keys(&["kind", "setback_first_mm", "setback_second_mm"])?;
            EdgeOperation::Chamfer {
                setback_first_mm: measure_from_json(op.field("setback_first_mm")?)?,
                setback_second_mm: measure_from_json(op.field("setback_second_mm")?)?,
            }
        }
        _ => return Err("section_history_unknown_operation"),
    };
    let text = |k: &str| -> Result<String> { Ok(v.field(k)?.text()?.to_owned()) };
    Ok(TreatmentStep {
        contour: text("contour")?,
        first: text("first")?,
        second: text("second")?,
        operation,
    })
}
