//! Three incident full-length bevels on a rectangular stock or in a certified volume chart.
//! The operator consumes native parents and never inspects recipe types.
mod mapped;
pub(super) use mapped::certified_parent;
pub use mapped::mapped_junction;
mod sew;
pub(super) use sew::{sew as sew_cells, Side};
pub(super) use stock::metadata;
mod split;
mod stock;
use crate::{
    constraint_system::Ratio,
    exact::{
        bezier::Q,
        vector::{cross3_q, dot3_q, encode_controls},
    },
    nurbs_body::{DesignBoundaryRegion, WideNurbsBody},
    nurbs_volume::{rational, WideNurbsVolume},
};
use num_traits::{One, Signed, Zero};
use std::array::from_fn;
type Point = [Q; 3];
type Cell = [Point; 8];
type Result<T> = std::result::Result<T, &'static str>;

/// Select the vertex on an existing parent. Setbacks are measured in mm
/// along its three inward edge directions, in parent axis order. The three
/// side profiles join a single planar tip in normalized setback coordinates.
/// Failure leaves the original body untouched.
pub fn chamfer(
    body: &WideNurbsBody,
    parent: &str,
    upper: [bool; 3],
    setbacks: [Ratio; 3],
    operation: &str,
) -> Result<WideNurbsBody> {
    identity(body, operation)?;
    let stock = stock::Stock::read(body, parent, upper, setbacks.map(rational))?;
    construct(&stock, operation, |p| Ok(p))
}

pub(super) fn identity(body: &WideNurbsBody, operation: &str) -> Result<()> {
    if operation.trim().is_empty()
        || operation.chars().any(char::is_control)
        || body
            .boundary_regions
            .iter()
            .any(|f| f.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some(operation))
    {
        return Err("missing or reused chamfer operation identity");
    }
    Ok(())
}

fn construct(
    stock: &stock::Stock,
    operation: &str,
    mut convert: impl FnMut(WideNurbsVolume) -> Result<WideNurbsVolume>,
) -> Result<WideNurbsBody> {
    let mut cells = split::partition(&stock.limit);
    let mut parents = Vec::new();
    for (i, c) in cells.iter_mut().enumerate() {
        let mut net = c.each_ref().map(|p| stock.point(p));
        let direction = |n: usize| from_fn(|k| &net[n][k] - &net[0][k]);
        if dot3_q(&cross3_q(&direction(4), &direction(2)), &direction(1)).is_negative() {
            for j in (0..8).step_by(2) {
                net.swap(j, j + 1);
                c.swap(j, j + 1);
            }
        }
        let controls = encode_controls::<i128>(&net, [0; 3]).map_err(|e| e.message())?;
        let (_, coeff) = crate::exact::tensor_jacobian::scaled_jacobian([1; 3], &controls)?;
        if !coeff.iter().all(Signed::is_positive) {
            return Err("trihedral map lacks strict Bernstein certificate");
        }
        let (a, b) = (Ratio::new(0, 1)?, Ratio::new(1, 1)?);
        parents.push(convert(WideNurbsVolume {
            id: format!("{operation}/cell{i}"),
            degrees: [1; 3],
            shape: [2; 3],
            knots: from_fn(|_| vec![a, a, b, b]),
            controls,
        })?);
    }
    sew::assemble(stock, &cells, parents, operation)
}

pub(super) fn origin_chord(v: &WideNurbsVolume, axis: usize) -> Point {
    stock::ray(v, [false; 3], axis)
}
