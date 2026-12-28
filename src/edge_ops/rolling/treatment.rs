//! Selection on the original audited complex. No dependence on host naming.
//! Region indices are revision-local, paired with exact edge witnesses.
use super::{whole, Ratio, Result, WideNurbsBody};
use crate::exact::bezier::Q;
use crate::{
    edge_ops::trihedral,
    section_patches::{floor_history::FloorRound, floor_round},
};

#[derive(Clone, Copy)]
pub struct Seed {
    /// Index into the operand's boundary regions. It must adjoin the floor.
    pub wall: usize,
    /// A physical point on the desired original edge in millimetres.
    pub at: [Ratio; 3],
}

#[derive(Clone, Copy)]
pub struct Stroke<'a> {
    pub seed: Seed,
    pub radius: Ratio,
    pub operation: &'a str,
}

/// A single transaction on an immutable operand. The strategy is determined
/// by incidence and treatment order. No fallback after an unproved result.
pub enum Request<'a> {
    Whole {
        parent: &'a str,
        axis: usize,
        upper: [bool; 2],
        radius: Ratio,
        spans: [usize; 2],
        operation: &'a str,
    },
    /// The floor is a design feature, potentially carried by several regions.
    /// Each pick expands along the maximal regular tangent continuation.
    Chains {
        floor: &'a str,
        ordered: &'a [Stroke<'a>],
    },
    /// Two chains and the common upright at their right-angle meeting.
    Vertex {
        floor: &'a str,
        seeds: [Seed; 2],
        radius: Ratio,
        operation: &'a str,
    },
    BevelVertex {
        parent: &'a str,
        upper: [bool; 3],
        setbacks: [Ratio; 3],
        operation: &'a str,
    },
    /// Host-named chains use the same local selection and continuation engine.
    History(&'a FloorRound),
}

pub fn apply(body: &WideNurbsBody, request: Request<'_>) -> Result<whole::RoundedStock> {
    let out = match request {
        Request::Whole {
            parent,
            axis,
            upper,
            radius,
            spans,
            operation,
        } => return whole::construct(body, parent, axis, upper, radius, spans, operation),
        Request::BevelVertex {
            parent,
            upper,
            setbacks,
            operation,
        } => trihedral::chamfer(body, parent, upper, setbacks, operation)?,
        Request::Chains { floor, ordered } => floor_round::native(body, floor, ordered, false)?,
        Request::Vertex {
            floor,
            seeds,
            radius,
            operation,
        } => {
            let ordered = seeds.map(|seed| Stroke {
                seed,
                radius,
                operation,
            });
            floor_round::native(body, floor, &ordered, true)?
        }
        Request::History(edit) => edit.evaluate(body)?,
    };
    Ok(whole::RoundedStock {
        body: out,
        max_deviation_mm: Q::from_integer(0.into()),
    })
}
