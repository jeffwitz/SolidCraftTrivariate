//! Exact N1 preparation of convex prism fans at a straight cap-edge endpoint.
//!
//! Each sector receives two isoparametric cuts. Their interior intersection
//! is moved onto the entering contact point, leaving the sector boundary
//! unchanged. The four resulting sections partition the original
//! convex quadrilateral into two triangles and two convex quadrilaterals.
//! The corner triangle is then parameterized radially from the endpoint so
//! that its cap trace matches a terminal polar wedge exactly.

use std::collections::{BTreeMap, BTreeSet};

use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::{
    bracket::BracketBlock,
    exact::{
        bezier::evaluate,
        rational_vectors_parallel,
        vector::{cross3_q, dot3_q, encode_homogeneous_q},
    },
    incidence::{enumerate_faces, BlockSide, Interface},
    mapped_cut_propagation::{CutParameter, CutRequest, PropagatedCut, PropagatedPlan},
};

use super::{cap_edge::CapEdgeConstruction, selection::BlockEdgeSpan};

#[path = "terminal_fan_support.rs"]
mod support;

type Point = [Q; 3];
type PreparedSpan = (usize, BlockEdgeSpan, CapEdgeConstruction);

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) enum TerminalFanRefusal {
    Incidence(&'static str),
    LineageUnavailable,
    UnsupportedPrism,
    InvalidFan,
    OffsetOutsideSector,
    ObliqueEndpointBoundary,
    LongitudinalCut,
    ExtraSectorCuts,
    InvalidPreparation,
    ArithmeticOverflow,
}

/// A sector in incidence order, from the selected span toward the stock end.
#[derive(Clone, Debug)]
pub(crate) struct TerminalFanCell {
    pub source_index: usize,
    pub prepared_index: usize,
    /// Endpoint on the selected source span's parameter axis, before the
    /// central tile's possible sweep reversal.
    pub selected_endpoint_upper: bool,
    pub exit_side: BlockSide,
    pub exit_plane: [[i64; 4]; 3],
    pub cap_side: BlockSide,
    pub corner: [usize; 3],
    pub entry_axis: usize,
    pub exit_axis: usize,
    pub entry_cut: CutParameter,
    pub exit_cut: CutParameter,
    /// Conforming layers below/above the treated cap are prepared identically
    /// to preserve cap traces, but retain their complete triangular prism.
    pub support_only: bool,
    displacement: Point,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct TerminalFanPlan {
    pub cuts: Vec<CutRequest>,
    pub cells: Vec<TerminalFanCell>,
    selected_axes: Vec<(usize, usize)>,
}

#[derive(Clone, Debug)]
pub(crate) struct TerminalFanWedge {
    pub cell_index: usize,
    pub removed_child: usize,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct TerminalFanPrepared {
    pub wedges: Vec<TerminalFanWedge>,
    /// Old child side -> new child side, including the contact and collapsed
    /// sides. Apply this map when transferring `boundary_children` lineage.
    pub face_remaps: BTreeMap<BlockSide, BlockSide>,
}

struct WallFrame {
    origin: Point,
    normal: Point,
    cap_normal: Point,
    edge: Point,
    distance: Q,
}

/// Detect terminal sectors by exact face incidence and existing cap lineage.
/// No geometric proximity or fixture identity participates in traversal.
pub(crate) fn plan_terminal_fans(
    blocks: &[BracketBlock],
    prepared: &[PreparedSpan],
    features: &BTreeMap<BlockSide, String>,
    initial_cuts: &[PropagatedCut],
) -> Result<TerminalFanPlan, TerminalFanRefusal> {
    let incidence = enumerate_faces(blocks).map_err(TerminalFanRefusal::Incidence)?;
    let indices: BTreeMap<_, _> = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| (block.id.as_str(), index))
        .collect();
    let selected: BTreeSet<_> = prepared.iter().map(|(index, _, _)| *index).collect();
    let mut result = TerminalFanPlan {
        selected_axes: prepared
            .iter()
            .map(|(index, span, _)| (*index, span.parameter_axis))
            .collect(),
        ..Default::default()
    };
    for (prepared_index, (source_index, span, construction)) in prepared.iter().enumerate() {
        if span.parameter_axis == 2 {
            continue;
        }
        let cap = span
            .fixed_sides
            .iter()
            .find(|side| side.axis == 2)
            .ok_or(TerminalFanRefusal::UnsupportedPrism)?;
        let cap_feature = features
            .get(cap)
            .ok_or(TerminalFanRefusal::LineageUnavailable)?;
        let source = &blocks[*source_index];
        certify_prism(source, true)?;
        let frame = wall_frame(source, span, construction)?;
        for upper in [false, true] {
            let end = BlockSide {
                block: source.id.clone(),
                axis: span.parameter_axis,
                upper,
            };
            let Some(entry) = opposite(&incidence.interfaces, &end) else {
                if !features.contains_key(&end) {
                    return Err(TerminalFanRefusal::LineageUnavailable);
                }
                let mut origin = [0; 3];
                origin[end.axis] = usize::from(end.upper);
                let tangent = (0..3).filter(|axis| *axis != end.axis).collect::<Vec<_>>();
                let p = point(source.controls[flat(origin)]);
                let vectors: [Point; 2] = std::array::from_fn(|index| {
                    let mut other = origin;
                    other[tangent[index]] = 1;
                    difference(&point(source.controls[flat(other)]), &p)
                });
                if !rational_vectors_parallel(&cross3_q(&vectors[0], &vectors[1]), &frame.edge) {
                    return Err(TerminalFanRefusal::ObliqueEndpointBoundary);
                }
                continue;
            };
            let next = *indices
                .get(entry.block.as_str())
                .ok_or(TerminalFanRefusal::InvalidFan)?;
            if selected.contains(&next) {
                continue;
            }
            let mut corner = [0; 3];
            for side in &span.fixed_sides {
                corner[side.axis] = usize::from(side.upper);
            }
            corner[span.parameter_axis] = usize::from(upper);
            let endpoint = point(source.controls[flat(corner)]);
            walk_fan(
                blocks,
                &indices,
                &incidence.interfaces,
                features,
                &selected,
                initial_cuts,
                prepared_index,
                upper,
                cap.upper,
                cap_feature,
                &endpoint,
                &frame,
                entry,
                &mut result,
            )?;
        }
    }
    support::extend_support_layers(
        blocks,
        &indices,
        &incidence.interfaces,
        &selected,
        &mut result,
    )?;
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
fn walk_fan(
    blocks: &[BracketBlock],
    indices: &BTreeMap<&str, usize>,
    interfaces: &[Interface],
    features: &BTreeMap<BlockSide, String>,
    selected: &BTreeSet<usize>,
    initial_cuts: &[PropagatedCut],
    prepared_index: usize,
    endpoint_upper: bool,
    cap_upper: bool,
    cap_feature: &str,
    endpoint: &Point,
    frame: &WallFrame,
    mut entry: BlockSide,
    result: &mut TerminalFanPlan,
) -> Result<(), TerminalFanRefusal> {
    let mut visited = BTreeSet::new();
    let mut first_sector = true;
    loop {
        let index = *indices
            .get(entry.block.as_str())
            .ok_or(TerminalFanRefusal::InvalidFan)?;
        if selected.contains(&index)
            || !visited.insert(index)
            || result.cells.iter().any(|cell| cell.source_index == index)
        {
            return Err(TerminalFanRefusal::InvalidFan);
        }
        let cap = BlockSide {
            block: entry.block.clone(),
            axis: 2,
            upper: cap_upper,
        };
        if features.get(&cap).map(String::as_str) != Some(cap_feature) {
            return Err(TerminalFanRefusal::LineageUnavailable);
        }
        if entry.axis >= 2 {
            return Err(TerminalFanRefusal::UnsupportedPrism);
        }
        let entry_override = if first_sector {
            let entries = initial_cuts
                .iter()
                .filter(|cut| cut.block == index && cut.axis == 1 - entry.axis)
                .map(|cut| cut.parameter)
                .collect::<Vec<_>>();
            let [parameter] = entries.as_slice() else {
                return Err(TerminalFanRefusal::ExtraSectorCuts);
            };
            Some(*parameter)
        } else {
            None
        };
        let cell = plan_cell(
            &blocks[index],
            index,
            prepared_index,
            endpoint_upper,
            entry,
            cap,
            endpoint,
            frame,
            entry_override,
        )?;
        for (axis, parameter) in [
            (cell.entry_axis, cell.entry_cut),
            (cell.exit_axis, cell.exit_cut),
        ] {
            result.cuts.push(CutRequest {
                block: index,
                axis,
                parameter,
                provenance: "terminal fan contact-plane preparation".into(),
            });
        }
        let next = opposite(interfaces, &cell.exit_side);
        if next.is_none() {
            if !features.contains_key(&cell.exit_side) {
                return Err(TerminalFanRefusal::LineageUnavailable);
            }
            let p = cell.exit_plane.map(point);
            let normal = cross3_q(&difference(&p[1], &p[0]), &difference(&p[2], &p[0]));
            if !rational_vectors_parallel(&normal, &frame.edge) {
                return Err(TerminalFanRefusal::ObliqueEndpointBoundary);
            }
        }
        result.cells.push(cell);
        first_sector = false;
        match next {
            Some(side) => entry = side,
            None => return Ok(()),
        }
    }
}

fn wall_frame(
    block: &BracketBlock,
    span: &BlockEdgeSpan,
    construction: &CapEdgeConstruction,
) -> Result<WallFrame, TerminalFanRefusal> {
    let cap = span
        .fixed_sides
        .iter()
        .find(|side| side.axis == 2)
        .ok_or(TerminalFanRefusal::UnsupportedPrism)?;
    let wall = span
        .fixed_sides
        .iter()
        .find(|side| side.axis != 2)
        .ok_or(TerminalFanRefusal::UnsupportedPrism)?;
    let mut corner = [0; 3];
    corner[cap.axis] = usize::from(cap.upper);
    corner[wall.axis] = usize::from(wall.upper);
    let origin = point(block.controls[flat(corner)]);
    let ray = |axis| {
        let mut other = corner;
        other[axis] = 1 - other[axis];
        difference(&point(block.controls[flat(other)]), &origin)
    };
    let edge = ray(span.parameter_axis);
    let wall_ray = ray(wall.axis);
    let cap_ray = ray(cap.axis);
    let mut normal = cross3_q(&cap_ray, &edge);
    if dot3_q(&normal, &wall_ray).is_negative() {
        normal = normal.map(|value| -value);
    }
    let center = point(
        *construction
            .tile
            .controls
            .first()
            .ok_or(TerminalFanRefusal::InvalidFan)?,
    );
    let distance = dot3_q(&normal, &difference(&center, &origin));
    if distance <= Q::zero() {
        return Err(TerminalFanRefusal::OffsetOutsideSector);
    }
    Ok(WallFrame {
        origin,
        normal,
        cap_normal: cross3_q(&edge, &wall_ray),
        edge,
        distance,
    })
}

#[allow(clippy::too_many_arguments)]
fn plan_cell(
    block: &BracketBlock,
    source_index: usize,
    prepared_index: usize,
    selected_endpoint_upper: bool,
    entry_side: BlockSide,
    cap_side: BlockSide,
    endpoint: &Point,
    frame: &WallFrame,
    entry_override: Option<CutParameter>,
) -> Result<TerminalFanCell, TerminalFanRefusal> {
    certify_prism(block, true)?;
    if entry_side.axis == 2 {
        return Err(TerminalFanRefusal::InvalidFan);
    }
    let corners = (0..2)
        .flat_map(|u| (0..2).map(move |v| [u, v, usize::from(cap_side.upper)]))
        .filter(|index| point(block.controls[flat(*index)]) == *endpoint)
        .collect::<Vec<_>>();
    let [corner] = corners.as_slice() else {
        return Err(TerminalFanRefusal::InvalidFan);
    };
    let corner = *corner;
    if corner[entry_side.axis] != usize::from(entry_side.upper) {
        return Err(TerminalFanRefusal::InvalidFan);
    }
    let entry_axis = 1 - entry_side.axis;
    let exit_axis = entry_side.axis;
    let exit_side = BlockSide {
        block: block.id.clone(),
        axis: entry_axis,
        upper: corner[entry_axis] != 0,
    };
    let plane = |axis| {
        let mut ray = corner;
        ray[axis] = 1 - ray[axis];
        let mut down = corner;
        down[2] = 1 - down[2];
        [
            block.controls[flat(corner)],
            block.controls[flat(ray)],
            block.controls[flat(down)],
        ]
    };
    let entry_plane = plane(entry_axis);
    let exit_plane = plane(exit_axis);
    if !dot3_q(&frame.normal, &difference(&point(entry_plane[2]), endpoint)).is_zero() {
        return Err(TerminalFanRefusal::UnsupportedPrism);
    }
    for control in block
        .controls
        .iter()
        .skip(usize::from(cap_side.upper))
        .step_by(2)
    {
        if !dot3_q(
            &frame.cap_normal,
            &difference(&point(*control), &frame.origin),
        )
        .is_zero()
        {
            return Err(TerminalFanRefusal::UnsupportedPrism);
        }
    }
    let parameter = |control: [i64; 4], axis| {
        let distance = dot3_q(&frame.normal, &difference(&point(control), endpoint));
        if distance <= frame.distance {
            return Err(TerminalFanRefusal::OffsetOutsideSector);
        }
        let inward = &frame.distance / distance;
        cut(if corner[axis] == 0 {
            inward
        } else {
            Q::one() - inward
        })
    };
    let physical_entry = parameter(entry_plane[1], entry_axis)?;
    let entry_cut = entry_override.unwrap_or(physical_entry);
    let exit_cut = parameter(exit_plane[1], exit_axis)?;
    let mut parameters = [Q::zero(), Q::zero(), Q::zero()];
    parameters[entry_axis] = cut_value(entry_cut);
    parameters[exit_axis] = cut_value(exit_cut);
    let intersection = prism_value(block, &parameters);
    parameters[exit_axis] = Q::from_integer(corner[exit_axis].into());
    let target = prism_value(block, &parameters);
    Ok(TerminalFanCell {
        source_index,
        prepared_index,
        selected_endpoint_upper,
        exit_side,
        exit_plane,
        cap_side,
        corner,
        entry_axis,
        exit_axis,
        entry_cut,
        exit_cut,
        support_only: false,
        displacement: difference(&target, &intersection),
    })
}

/// Mutate only the already-closed cut children. The caller retains its atomic
/// candidate until the final shell, geometric, and coverage audits succeed.
pub(crate) fn apply_terminal_fans(
    propagation: &mut PropagatedPlan,
    plan: &TerminalFanPlan,
) -> Result<TerminalFanPrepared, TerminalFanRefusal> {
    if propagation
        .cuts
        .iter()
        .any(|cut| plan.selected_axes.contains(&(cut.block, cut.axis)))
    {
        return Err(TerminalFanRefusal::LongitudinalCut);
    }
    let mut result = TerminalFanPrepared::default();
    for (cell_index, cell) in plan.cells.iter().enumerate() {
        validate_sector_cuts(propagation, cell)?;
        let ids = &propagation
            .source_to_children
            .get(cell.source_index)
            .ok_or(TerminalFanRefusal::InvalidPreparation)?
            .1;
        let children = propagation
            .blocks
            .iter()
            .enumerate()
            .filter(|(_, block)| ids.contains(&block.id))
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        let mut removed = None;
        for child_index in children {
            let sides = propagation
                .boundary_children
                .iter()
                .filter(|side| {
                    side.source_block == cell.source_index && side.child_block == child_index
                })
                .map(|side| (side.axis, side.upper))
                .collect::<BTreeMap<_, _>>();
            let a = usize::from(
                *sides
                    .get(&cell.entry_axis)
                    .ok_or(TerminalFanRefusal::ExtraSectorCuts)?,
            );
            let b = usize::from(
                *sides
                    .get(&cell.exit_axis)
                    .ok_or(TerminalFanRefusal::ExtraSectorCuts)?,
            );
            let child = &mut propagation.blocks[child_index];
            move_intersection(child, cell, a, b)?;
            if a == cell.corner[cell.entry_axis] && b == cell.corner[cell.exit_axis] {
                canonicalize_triangle(child, cell, &mut result.face_remaps)?;
                if !cell.support_only && sides.get(&2) == Some(&cell.cap_side.upper) {
                    if removed.replace(child_index).is_some() {
                        return Err(TerminalFanRefusal::InvalidPreparation);
                    }
                }
            }
            certify_prism(child, false)?;
        }
        if !cell.support_only {
            result.wedges.push(TerminalFanWedge {
                cell_index,
                removed_child: removed.ok_or(TerminalFanRefusal::InvalidPreparation)?,
            });
        }
    }
    Ok(result)
}

fn validate_sector_cuts(
    propagation: &PropagatedPlan,
    cell: &TerminalFanCell,
) -> Result<(), TerminalFanRefusal> {
    for (axis, expected) in [
        (cell.entry_axis, Some(cell.entry_cut)),
        (cell.exit_axis, Some(cell.exit_cut)),
        (2, None),
    ] {
        let cuts = propagation
            .cuts
            .iter()
            .filter(|cut| cut.block == cell.source_index && cut.axis == axis)
            .map(|cut| cut.parameter)
            .collect::<Vec<_>>();
        if axis == 2 && cell.support_only && cuts.len() <= 1 {
            continue;
        }
        if cuts.len() != 1 || expected.is_some_and(|expected| cuts[0] != expected) {
            return Err(TerminalFanRefusal::ExtraSectorCuts);
        }
    }
    Ok(())
}

fn move_intersection(
    block: &mut BracketBlock,
    cell: &TerminalFanCell,
    a_boundary: usize,
    b_boundary: usize,
) -> Result<(), TerminalFanRefusal> {
    let mut controls = block
        .controls
        .iter()
        .map(|control| control.map(|x| Q::from_integer(x.into())))
        .collect::<Vec<_>>();
    for cap in 0..2 {
        let mut index = [0; 3];
        index[cell.entry_axis] = 1 - a_boundary;
        index[cell.exit_axis] = 1 - b_boundary;
        index[2] = cap;
        let control = &mut controls[flat(index)];
        for axis in 0..3 {
            let change = &cell.displacement[axis] * &control[3];
            control[axis] += change;
        }
    }
    block.controls =
        encode_homogeneous_q(&controls).map_err(|_| TerminalFanRefusal::ArithmeticOverflow)?;
    Ok(())
}

fn canonicalize_triangle(
    block: &mut BracketBlock,
    cell: &TerminalFanCell,
    remaps: &mut BTreeMap<BlockSide, BlockSide>,
) -> Result<(), TerminalFanRefusal> {
    let a = cell.entry_axis;
    let b = cell.exit_axis;
    for cap in 0..2 {
        let mut o = cell.corner;
        o[2] = cap;
        let mut p = o;
        p[a] = 1 - p[a];
        let mut r = o;
        r[b] = 1 - r[b];
        let [origin, entry, exit] = [o, p, r].map(|index| block.controls[flat(index)]);
        for i in 0..2 {
            for j in 0..2 {
                let mut index = o;
                index[a] = i;
                index[b] = j;
                block.controls[flat(index)] = if i == o[a] {
                    origin
                } else if j == o[b] {
                    entry
                } else {
                    exit
                };
            }
        }
    }
    // Entry ray keeps its side. Exit ray and contact side move; the old
    // collapsed face becomes the radial endpoint face.
    for ((axis, upper), (new_axis, new_upper)) in [
        ((b, cell.corner[b] != 0), (b, cell.corner[b] != 0)),
        ((a, cell.corner[a] != 0), (b, cell.corner[b] == 0)),
        ((b, cell.corner[b] == 0), (a, cell.corner[a] == 0)),
        ((a, cell.corner[a] == 0), (a, cell.corner[a] != 0)),
    ] {
        remaps.insert(
            BlockSide {
                block: block.id.clone(),
                axis,
                upper,
            },
            BlockSide {
                block: block.id.clone(),
                axis: new_axis,
                upper: new_upper,
            },
        );
    }
    Ok(())
}

/// For a translation prism, the section Jacobian is affine in `(u,v)`.
/// Its exact four corner values therefore prove its sign everywhere; this
/// is a determinant certificate, not a geometric sampling test.
fn certify_prism(block: &BracketBlock, strict: bool) -> Result<(), TerminalFanRefusal> {
    if block.degrees != [1, 1, 1]
        || block.controls.len() != 8
        || block.controls[0][3] <= 0
        || block
            .controls
            .iter()
            .any(|control| control[3] != block.controls[0][3])
    {
        return Err(TerminalFanRefusal::UnsupportedPrism);
    }
    let at = |u, v, w| point(block.controls[flat([u, v, w])]);
    let extrusion = difference(&at(0, 0, 1), &at(0, 0, 0));
    let mut positive = false;
    for u in 0..2 {
        for v in 0..2 {
            if difference(&at(u, v, 1), &at(u, v, 0)) != extrusion {
                return Err(TerminalFanRefusal::UnsupportedPrism);
            }
            let du = difference(&at(1, v, 0), &at(0, v, 0));
            let dv = difference(&at(u, 1, 0), &at(u, 0, 0));
            let determinant = dot3_q(&cross3_q(&du, &dv), &extrusion);
            if determinant.is_negative() || (strict && determinant.is_zero()) {
                return Err(TerminalFanRefusal::InvalidPreparation);
            }
            positive |= determinant.is_positive();
        }
    }
    if positive {
        Ok(())
    } else {
        Err(TerminalFanRefusal::InvalidPreparation)
    }
}

fn prism_value(block: &BracketBlock, parameters: &[Q; 3]) -> Point {
    let mut net = block
        .controls
        .iter()
        .map(|control| point(*control))
        .collect::<Vec<_>>();
    for axis in (0..3).rev() {
        net = net
            .chunks(2)
            .map(|pair| evaluate(pair, &parameters[axis]))
            .collect();
    }
    net.remove(0)
}

fn opposite(interfaces: &[Interface], side: &BlockSide) -> Option<BlockSide> {
    interfaces.iter().find_map(|interface| {
        if &interface.first == side {
            Some(interface.second.clone())
        } else if &interface.second == side {
            Some(interface.first.clone())
        } else {
            None
        }
    })
}

fn cut(value: Q) -> Result<CutParameter, TerminalFanRefusal> {
    CutParameter::new(
        value
            .numer()
            .to_i128()
            .ok_or(TerminalFanRefusal::ArithmeticOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(TerminalFanRefusal::ArithmeticOverflow)?,
    )
    .map_err(|_| TerminalFanRefusal::OffsetOutsideSector)
}

fn cut_value(value: CutParameter) -> Q {
    Q::new(value.numerator.into(), value.denominator.into())
}
fn flat(index: [usize; 3]) -> usize {
    (index[0] * 2 + index[1]) * 2 + index[2]
}
fn point(control: [i64; 4]) -> Point {
    std::array::from_fn(|axis| Q::new(control[axis].into(), control[3].into()))
}
fn difference(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|axis| &a[axis] - &b[axis])
}
