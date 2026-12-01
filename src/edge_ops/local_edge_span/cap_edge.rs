//! Exact cap-edge replacement for constant-gauge, right-angle prism spans.
//!
//! The source span is cut at the two physical setbacks. Its corner child is
//! replaced by a swept rational profile whose collapsed radial face is a
//! parameter singularity, not a physical boundary. The original boundary
//! patches are mapped to their surviving children; the profile sweep receives
//! a new design-face identity.

use std::collections::{BTreeMap, BTreeSet};

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

use crate::{
    bracket::BracketBlock,
    edge_ops::{EdgeOperation, RationalMeasure},
    exact::{normalize_homogeneous, vector::cross3_i128},
    incidence::BlockSide,
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, ProfileRefusal, RationalLength, TangentSegment, Vector2,
    },
    mapped_cut_propagation::{propagate_exact_cuts, CutParameter, CutRequest},
};

use super::{
    metric_frame::{
        contact_frame, endpoint_frame, length_interval, outward_scale_bounds,
        rational_measure_ceil, rational_measure_nearest, transform_tile_rational, MetricFrameError,
    },
    selection::BlockEdgeSpan,
    tile::build_translation_tile,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum CapEdgeRefusal {
    UnsupportedAffineBlock,
    UnsupportedSpan,
    MissingSourceFace,
    OffsetNotCertifiable,
    NonOrthogonalFrame,
    AsymmetricChamferUnavailable,
    SizeExceedsLocalLimit,
    ArithmeticOverflow,
    CutPropagationFailed,
    ProfileConstructionFailed,
    TileConstructionFailed,
    InvalidCandidate,
}

/// Candidate blocks and their inherited design-face ownership.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CapEdgeConstruction {
    pub blocks: Vec<BracketBlock>,
    /// `(candidate side, source design-face identity)` for all inherited faces.
    pub inherited_faces: Vec<(BlockSide, String)>,
    /// Exact side-to-side lineage map for inherited patches. Unlike a feature
    /// label, this preserves the source design-face record without guessing.
    pub inherited_face_sources: Vec<(BlockSide, BlockSide)>,
    pub treatment_face: BlockSide,
    pub cut_count: usize,
    pub removed_corner_block: String,
    pub edge_length_mm: RationalMeasure,
    pub edge_length_error_mm: RationalMeasure,
    pub cross_section_scale_lower: RationalMeasure,
    pub cross_section_scale_upper: RationalMeasure,
    pub approximation_bound_mm: Option<RationalMeasure>,
    /// Parametric cuts before global closure. `block` is zero here and is
    /// rebound by the chain adapter to the source block index.
    pub cut_requests: [CutRequest; 2],
    /// Parametric contact rows and their replacement controls. Indices are in
    /// the corner child's tensor net; callers propagate them through exact
    /// face orientations rather than matching unrelated controls by position.
    pub contact_replacements: Vec<ContactRowReplacement>,
    /// Polar treatment block, separated from the one-block audit result.
    pub tile: BracketBlock,
    /// Directed source edge vector before orientation normalization.
    pub edge_vector: [i128; 3],
    pub edge_start_upper: bool,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ContactRowReplacement {
    pub indices: Vec<[usize; 3]>,
    pub target_controls: Vec<[i64; 4]>,
}

/// Replace one straight cap edge of a single trilinear prism block.
///
/// The supported span has one cap side on parameter axis 2 and one lateral
/// side on parameter axis 0 or 1. The source cell must be a degree-(1,1,1)
/// prism with one constant positive homogeneous weight and perpendicular
/// cap/wall faces. Nonmatching inputs are refused before publication.
pub fn construct_affine_cap_edge(
    block: &BracketBlock,
    source_faces: &[(BlockSide, String)],
    span: &BlockEdgeSpan,
    operation: &EdgeOperation,
    treatment_id: &str,
) -> Result<CapEdgeConstruction, CapEdgeRefusal> {
    let source_weight = block.controls.first().map(|point| point[3]).unwrap_or(0);
    if block.degrees != [1, 1, 1]
        || block.controls.len() != 8
        || source_weight <= 0
        || block.controls.iter().any(|point| point[3] != source_weight)
    {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
    }
    let extrusion: [i128; 3] = std::array::from_fn(|axis| {
        i128::from(block.controls[1][axis]) - i128::from(block.controls[0][axis])
    });
    for pair in block.controls.chunks_exact(2) {
        let delta =
            std::array::from_fn(|axis| i128::from(pair[1][axis]) - i128::from(pair[0][axis]));
        if delta != extrusion {
            // Both the fan partition and the swept-area volume proof require
            // a translation prism, including for a vertical selected edge.
            return Err(CapEdgeRefusal::UnsupportedAffineBlock);
        }
    }
    if treatment_id.is_empty() || span.block != block.id || span.parameter_axis > 2 {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    }
    let [first_side, second_side] = &span.fixed_sides;
    if first_side.block != block.id
        || second_side.block != block.id
        || first_side.axis == second_side.axis
        || first_side.axis == span.parameter_axis
        || second_side.axis == span.parameter_axis
    {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    }
    let (cap_side, wall_side) = if first_side.axis == 2 {
        (first_side, second_side)
    } else if second_side.axis == 2 {
        (second_side, first_side)
    } else if span.parameter_axis == 2 && first_side.axis < 2 && second_side.axis < 2 {
        // A class-V edge is the common extrusion edge of two lateral faces.
        // Reuse the same 2D polar profile with its two transverse axes.
        (second_side, first_side)
    } else {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    };
    if wall_side.axis > 1 {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    }

    let source_feature = |side: &BlockSide| {
        source_faces
            .iter()
            .find(|(candidate, _)| candidate == side)
            .map(|(_, feature)| feature.clone())
    };
    let source_features = source_faces
        .iter()
        .filter(|(side, _)| side.block == block.id)
        .map(|(side, feature)| ((side.axis, side.upper), feature.clone()))
        .collect::<BTreeMap<_, _>>();
    if source_features.len() != source_faces.len() {
        return Err(CapEdgeRefusal::MissingSourceFace);
    }

    let wall_axis = wall_side.axis;
    let cap_axis = cap_side.axis;
    let edge_axis = span.parameter_axis;
    if source_feature(wall_side).is_none() || source_feature(cap_side).is_none() {
        return Err(CapEdgeRefusal::MissingSourceFace);
    }
    let edge_start = corner_point(
        block,
        edge_axis,
        false,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
    )?;
    let edge_end = corner_point(
        block,
        edge_axis,
        true,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
    )?;
    let edge_vector = subtract(edge_end, edge_start)?;
    let wall_vector = inward_transverse_vector(
        block,
        edge_axis,
        false,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
    )?;
    let wall_vector_at_end = inward_transverse_vector(
        block,
        edge_axis,
        true,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
    )?;
    let cap_vector = inward_transverse_vector(
        block,
        edge_axis,
        false,
        cap_axis,
        cap_side.upper,
        wall_axis,
        wall_side.upper,
    )?;
    let cap_vector_at_end = inward_transverse_vector(
        block,
        edge_axis,
        true,
        cap_axis,
        cap_side.upper,
        wall_axis,
        wall_side.upper,
    )?;
    let wall_projection = projected_axis(wall_vector, edge_vector, dot(edge_vector, edge_vector)?)?;
    let wall_projection_end = projected_axis(
        wall_vector_at_end,
        edge_vector,
        dot(edge_vector, edge_vector)?,
    )?;
    let cap_projection = projected_axis(cap_vector, edge_vector, dot(edge_vector, edge_vector)?)?;
    let cap_projection_end = projected_axis(
        cap_vector_at_end,
        edge_vector,
        dot(edge_vector, edge_vector)?,
    )?;
    if !same_positive_direction(wall_projection, wall_projection_end)?
        || !same_positive_direction(cap_projection, cap_projection_end)?
    {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    }
    let edge_squared = dot(edge_vector, edge_vector)?;
    let inward_wall = wall_projection;
    let inward_cap = cap_projection;
    if dot(inward_wall, inward_cap)? != 0 {
        return Err(CapEdgeRefusal::NonOrthogonalFrame);
    }
    let edge_numerator =
        cross3_i128(inward_wall, inward_cap).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let Some(pivot) = edge_numerator
        .iter()
        .position(|coordinate| *coordinate != 0)
    else {
        return Err(CapEdgeRefusal::NonOrthogonalFrame);
    };
    let parallel = (0..3).try_fold(true, |parallel, axis| {
        let left = edge_numerator[axis]
            .checked_mul(edge_vector[pivot])
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
        let right = edge_numerator[pivot]
            .checked_mul(edge_vector[axis])
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
        Ok::<_, CapEdgeRefusal>(parallel && left == right)
    })?;
    if !parallel {
        return Err(CapEdgeRefusal::NonOrthogonalFrame);
    }
    let edge_orientation = dot(edge_numerator, edge_vector)?;
    if edge_orientation == 0 {
        return Err(CapEdgeRefusal::NonOrthogonalFrame);
    }
    let edge_start_upper = edge_orientation < 0;

    let (profile_operation, setback_wall, setback_cap) = match operation {
        EdgeOperation::Fillet { radius_mm } => {
            let radius = rational_length(*radius_mm)?;
            (ProfileOperation::Fillet { radius }, radius, radius)
        }
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => {
            if setback_first_mm != setback_second_mm {
                return Err(CapEdgeRefusal::AsymmetricChamferUnavailable);
            }
            let setback = rational_length(*setback_first_mm)?;
            (
                ProfileOperation::Chamfer {
                    distance_first: setback,
                    distance_second: setback,
                },
                setback,
                setback,
            )
        }
    };
    let wall_distance = rational_length_value(setback_wall)?;
    let cap_distance = rational_length_value(setback_cap)?;
    let projection_scale = BigRational::from_integer(BigInt::from(edge_squared));
    let source_weight_rational = BigRational::from_integer(BigInt::from(source_weight));
    let wall_scaled_distance = &wall_distance * &projection_scale * &source_weight_rational;
    let cap_scaled_distance = &cap_distance * &projection_scale * &source_weight_rational;
    let wall_frame =
        contact_frame(inward_wall, &wall_scaled_distance).map_err(map_metric_refusal)?;
    let cap_frame = contact_frame(inward_cap, &cap_scaled_distance).map_err(map_metric_refusal)?;
    let wall_cut = cut_parameter(&wall_frame.parameter, wall_side.upper)?;
    let cap_cut = cut_parameter(&cap_frame.parameter, cap_side.upper)?;
    let profile = construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: TangentSegment {
            name: format!("wall-axis-{wall_axis}"),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 1, y: 0 },
            extent: None,
        },
        second: TangentSegment {
            name: format!("cap-axis-{cap_axis}"),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 0, y: 1 },
            extent: None,
        },
        operation: profile_operation,
        material: MaterialOrientation::LeftOfFirstRail,
    })
    .map_err(|error| match error {
        ProfileRefusal::ContactOutsideSegment | ProfileRefusal::NonPositiveLength => {
            CapEdgeRefusal::SizeExceedsLocalLimit
        }
        ProfileRefusal::ArithmeticOverflow | ProfileRefusal::HomogeneousControlOverflow => {
            CapEdgeRefusal::ArithmeticOverflow
        }
        _ => CapEdgeRefusal::ProfileConstructionFailed,
    })?;

    let center_weight = setback_wall
        .denominator
        .checked_mul(setback_cap.denominator)
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    let center_x = setback_wall
        .numerator
        .checked_mul(setback_cap.denominator)
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    let center_y = setback_cap
        .numerator
        .checked_mul(setback_wall.denominator)
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    let center = normalize_homogeneous(&[[center_x, center_y, center_weight]])
        .map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?[0];
    let tile = build_translation_tile(
        format!("{}::treatment::{}", block.id, treatment_id),
        &profile,
        center,
        [0, 1],
    )
    .map_err(|_| CapEdgeRefusal::TileConstructionFailed)?;
    let origin = corner_point(
        block,
        edge_axis,
        edge_start_upper,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
    )?;
    let edge_sweep_direction = if edge_start_upper {
        negate(edge_vector)?
    } else {
        edge_vector
    };
    let wall_endpoints = endpoint_frame(
        [wall_vector, wall_vector_at_end],
        [inward_wall, wall_projection_end],
        &wall_frame,
        &wall_scaled_distance,
        &projection_scale,
        source_weight,
        edge_start_upper,
    )
    .map_err(map_metric_refusal)?;
    let cap_endpoints = endpoint_frame(
        [cap_vector, cap_vector_at_end],
        [inward_cap, cap_projection_end],
        &cap_frame,
        &cap_scaled_distance,
        &projection_scale,
        source_weight,
        edge_start_upper,
    )
    .map_err(map_metric_refusal)?;
    let tile = transform_tile_rational(
        tile,
        origin,
        &wall_endpoints,
        &cap_endpoints,
        edge_sweep_direction,
        source_weight,
    )
    .map_err(map_metric_refusal)?;

    let edge_length_raw = length_interval(edge_vector).map_err(map_metric_refusal)?;
    let edge_length_interval = (
        &edge_length_raw.0 / &source_weight_rational,
        &edge_length_raw.1 / &source_weight_rational,
    );
    let edge_length_midpoint = (&edge_length_interval.0 + &edge_length_interval.1)
        / BigRational::from_integer(BigInt::from(2));
    let edge_length_mm =
        rational_measure_nearest(&edge_length_midpoint).map_err(map_metric_refusal)?;
    let rounded_edge_length = BigRational::new(
        BigInt::from(edge_length_mm.numerator),
        BigInt::from(edge_length_mm.denominator),
    );
    let edge_length_error = (&edge_length_midpoint - &edge_length_interval.0)
        .max(&edge_length_interval.1 - &edge_length_midpoint)
        + (&rounded_edge_length - &edge_length_midpoint).abs();
    let edge_length_error_mm =
        rational_measure_ceil(&edge_length_error).map_err(map_metric_refusal)?;
    let wall_scale_lower = &wall_frame.parameter * &wall_frame.length_lower / &wall_scaled_distance;
    let wall_scale_upper = &wall_frame.parameter * &wall_frame.length_upper / &wall_scaled_distance;
    let cap_scale_lower = &cap_frame.parameter * &cap_frame.length_lower / &cap_scaled_distance;
    let cap_scale_upper = &cap_frame.parameter * &cap_frame.length_upper / &cap_scaled_distance;
    let cross_scale_lower = &wall_scale_lower * &cap_scale_lower;
    let cross_scale_upper = &wall_scale_upper * &cap_scale_upper;
    let (cross_section_scale_lower, cross_section_scale_upper) =
        outward_scale_bounds(&cross_scale_lower, &cross_scale_upper).map_err(map_metric_refusal)?;
    let approximation_bound_mm =
        if wall_frame.dyadic_bits.is_some() || cap_frame.dyadic_bits.is_some() {
            Some(RationalMeasure {
                numerator: crate::tolerance::APPROX.numerator,
                denominator: crate::tolerance::APPROX.denominator,
            })
        } else {
            None
        };

    let faces = [
        CutRequest {
            block: 0,
            axis: wall_axis,
            parameter: wall_cut,
            provenance: "cap-edge wall setback".into(),
        },
        CutRequest {
            block: 0,
            axis: cap_axis,
            parameter: cap_cut,
            provenance: "cap-edge cap setback".into(),
        },
    ];
    let plan = propagate_exact_cuts(std::slice::from_ref(block), &[], &faces, 8)
        .map_err(|_| CapEdgeRefusal::CutPropagationFailed)?;

    let mut corner_sides = BTreeMap::<usize, BTreeSet<(usize, bool)>>::new();
    for boundary in &plan.boundary_children {
        corner_sides
            .entry(boundary.child_block)
            .or_default()
            .insert((boundary.axis, boundary.upper));
    }
    let corner_candidates = corner_sides
        .iter()
        .filter(|(_, sides)| {
            sides.contains(&(wall_axis, wall_side.upper))
                && sides.contains(&(cap_axis, cap_side.upper))
        })
        .map(|(index, _)| *index)
        .collect::<Vec<_>>();
    let [corner_index] = corner_candidates.as_slice() else {
        return Err(CapEdgeRefusal::InvalidCandidate);
    };
    let corner_index = *corner_index;
    let contact_replacements = contact_row_replacements(
        block,
        &plan.blocks[corner_index],
        &tile,
        edge_axis,
        edge_start_upper,
        wall_axis,
        wall_side.upper,
        cap_axis,
        cap_side.upper,
        edge_vector,
        wall_vector,
        source_weight,
    )?;
    let removed_corner_block = plan.blocks[corner_index].id.clone();

    let mut output_blocks = Vec::with_capacity(plan.blocks.len());
    let mut remap = BTreeMap::new();
    for (index, child) in plan.blocks.iter().enumerate() {
        if index != corner_index {
            remap.insert(index, output_blocks.len());
            output_blocks.push(child.clone());
        }
    }
    output_blocks.push(tile.clone());

    let mut inherited_faces = Vec::new();
    let mut inherited_face_sources = Vec::new();
    let mut tile_end_sources = [None, None];
    for boundary in &plan.boundary_children {
        let source_side = BlockSide {
            block: block.id.clone(),
            axis: boundary.axis,
            upper: boundary.upper,
        };
        if boundary.child_block == corner_index {
            if boundary.axis == edge_axis {
                let tile_end = usize::from(boundary.upper != edge_start_upper);
                tile_end_sources[tile_end] = Some(source_side);
            }
            continue;
        }
        let child_index = *remap
            .get(&boundary.child_block)
            .ok_or(CapEdgeRefusal::InvalidCandidate)?;
        let candidate_side = BlockSide {
            block: output_blocks[child_index].id.clone(),
            axis: boundary.axis,
            upper: boundary.upper,
        };
        if let Some(feature) = source_feature(&source_side) {
            inherited_faces.push((candidate_side.clone(), feature));
            inherited_face_sources.push((candidate_side, source_side));
        }
    }
    for (tile_upper, source_side) in [
        (false, tile_end_sources[0].clone()),
        (true, tile_end_sources[1].clone()),
    ] {
        if let Some(source_side) = source_side {
            if let Some(feature) = source_feature(&source_side) {
                let candidate_side = BlockSide {
                    block: tile.id.clone(),
                    axis: 2,
                    upper: tile_upper,
                };
                inherited_faces.push((candidate_side.clone(), feature));
                inherited_face_sources.push((candidate_side, source_side));
            }
        }
    }
    inherited_faces.push((
        BlockSide {
            block: tile.id.clone(),
            axis: 0,
            upper: true,
        },
        treatment_id.to_owned(),
    ));

    let treatment_face = BlockSide {
        block: tile.id.clone(),
        axis: 0,
        upper: true,
    };
    let mut unique = BTreeSet::new();
    if inherited_faces
        .iter()
        .any(|(side, _)| !unique.insert((side.block.clone(), side.axis, side.upper)))
    {
        return Err(CapEdgeRefusal::InvalidCandidate);
    }
    Ok(CapEdgeConstruction {
        blocks: output_blocks,
        inherited_faces,
        inherited_face_sources,
        treatment_face,
        cut_count: 2,
        removed_corner_block,
        edge_length_mm,
        edge_length_error_mm,
        cross_section_scale_lower,
        cross_section_scale_upper,
        approximation_bound_mm,
        cut_requests: faces,
        contact_replacements,
        tile,
        edge_vector,
        edge_start_upper,
    })
}

fn projected_axis(
    axis: [i128; 3],
    edge: [i128; 3],
    edge_squared: i128,
) -> Result<[i128; 3], CapEdgeRefusal> {
    let projection_numerator = dot(axis, edge)?;
    let mut projected = [0; 3];
    for coordinate in 0..3 {
        projected[coordinate] = axis[coordinate]
            .checked_mul(edge_squared)
            .and_then(|value| {
                value.checked_sub(edge[coordinate].checked_mul(projection_numerator)?)
            })
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    }
    if projected.iter().all(|coordinate| *coordinate == 0) {
        return Err(CapEdgeRefusal::UnsupportedSpan);
    }
    Ok(projected)
}

fn inward_transverse_vector(
    block: &BracketBlock,
    edge_axis: usize,
    edge_upper: bool,
    transverse_axis: usize,
    transverse_upper: bool,
    other_axis: usize,
    other_upper: bool,
) -> Result<[i128; 3], CapEdgeRefusal> {
    let boundary = corner_point(
        block,
        edge_axis,
        edge_upper,
        transverse_axis,
        transverse_upper,
        other_axis,
        other_upper,
    )?;
    let interior = corner_point(
        block,
        edge_axis,
        edge_upper,
        transverse_axis,
        !transverse_upper,
        other_axis,
        other_upper,
    )?;
    subtract(interior, boundary)
}

fn same_positive_direction(a: [i128; 3], b: [i128; 3]) -> Result<bool, CapEdgeRefusal> {
    let cross = cross3_i128(a, b).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    Ok(cross == [0; 3] && dot(a, b)? > 0)
}

fn contact_row_replacements(
    source: &BracketBlock,
    corner: &BracketBlock,
    tile: &BracketBlock,
    edge_axis: usize,
    edge_start_upper: bool,
    wall_axis: usize,
    wall_upper: bool,
    cap_axis: usize,
    cap_upper: bool,
    edge_vector: [i128; 3],
    wall_vector: [i128; 3],
    source_weight: i64,
) -> Result<Vec<ContactRowReplacement>, CapEdgeRefusal> {
    if corner.degrees != [1, 1, 1] || tile.degrees[0] != 1 || tile.degrees[2] != 1 {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
    }
    let cap_normal =
        cross3_i128(edge_vector, wall_vector).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let degree = tile.degrees[1];
    let mut pc_row = Vec::with_capacity(2);
    let mut pc_indices = Vec::with_capacity(2);
    let mut axis_row = Vec::with_capacity(2);
    let mut axis_indices = Vec::with_capacity(2);
    for edge_upper in [false, true] {
        let origin = corner_point(
            source, edge_axis, edge_upper, wall_axis, wall_upper, cap_axis, cap_upper,
        )?;
        let sweep_index = usize::from(edge_upper != edge_start_upper);
        let mut old_index = [0; 3];
        old_index[edge_axis] = usize::from(edge_upper);
        old_index[wall_axis] = usize::from(!wall_upper);
        old_index[cap_axis] = usize::from(cap_upper);
        pc_indices.push(old_index);
        old_index[cap_axis] = usize::from(!cap_upper);
        axis_indices.push(old_index);

        let mut pc_target = None;
        for theta in [0, degree] {
            let candidate = tile.controls[tile_index(1, theta, sweep_index, degree)];
            if lies_in_cap_plane(candidate, origin, source_weight, cap_normal)? {
                if pc_target.replace(candidate).is_some() {
                    return Err(CapEdgeRefusal::InvalidCandidate);
                }
            }
        }
        let Some(new_pc) = pc_target else {
            return Err(CapEdgeRefusal::InvalidCandidate);
        };
        let new_o = tile.controls[tile_index(0, 0, sweep_index, degree)];
        pc_row.push(new_pc);
        axis_row.push(new_o);
    }
    let to_replacement = |target_controls, indices| ContactRowReplacement {
        indices,
        target_controls,
    };
    Ok(vec![
        to_replacement(pc_row, pc_indices),
        to_replacement(axis_row, axis_indices),
    ])
}

fn lies_in_cap_plane(
    control: [i64; 4],
    origin: [i128; 3],
    source_weight: i64,
    normal: [i128; 3],
) -> Result<bool, CapEdgeRefusal> {
    if source_weight <= 0 {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
    }
    let mut numerator = 0_i128;
    for axis in 0..3 {
        let delta = i128::from(control[axis])
            .checked_mul(i128::from(source_weight))
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?
            .checked_sub(
                origin[axis]
                    .checked_mul(i128::from(control[3]))
                    .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
            )
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
        numerator = numerator
            .checked_add(
                delta
                    .checked_mul(normal[axis])
                    .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
            )
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    }
    Ok(numerator == 0)
}

fn tile_index(rho: usize, theta: usize, sweep: usize, degree: usize) -> usize {
    (rho * (degree + 1) + theta) * 2 + sweep
}

fn euclidean_control(block: &BracketBlock, index: [usize; 3]) -> Result<[i128; 3], CapEdgeRefusal> {
    let control = block.controls[(index[0] * 2 + index[1]) * 2 + index[2]];
    if control[3] <= 0
        || block
            .controls
            .iter()
            .any(|candidate| candidate[3] != control[3])
    {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
    }
    Ok([
        i128::from(control[0]),
        i128::from(control[1]),
        i128::from(control[2]),
    ])
}

fn dot(a: [i128; 3], b: [i128; 3]) -> Result<i128, CapEdgeRefusal> {
    (0..3).try_fold(0_i128, |sum, axis| {
        sum.checked_add(
            a[axis]
                .checked_mul(b[axis])
                .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        )
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)
    })
}

fn negate(vector: [i128; 3]) -> Result<[i128; 3], CapEdgeRefusal> {
    Ok([
        vector[0]
            .checked_neg()
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        vector[1]
            .checked_neg()
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        vector[2]
            .checked_neg()
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
    ])
}

fn subtract(a: [i128; 3], b: [i128; 3]) -> Result<[i128; 3], CapEdgeRefusal> {
    Ok([
        a[0].checked_sub(b[0])
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        a[1].checked_sub(b[1])
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        a[2].checked_sub(b[2])
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
    ])
}

fn rational_length(value: RationalMeasure) -> Result<RationalLength, CapEdgeRefusal> {
    if value.numerator <= 0 || value.denominator <= 0 {
        return Err(CapEdgeRefusal::SizeExceedsLocalLimit);
    }
    Ok(RationalLength::new(value.numerator, value.denominator))
}

fn rational_length_value(value: RationalLength) -> Result<BigRational, CapEdgeRefusal> {
    if value.numerator <= 0 || value.denominator <= 0 {
        return Err(CapEdgeRefusal::SizeExceedsLocalLimit);
    }
    Ok(BigRational::new(
        BigInt::from(value.numerator),
        BigInt::from(value.denominator),
    ))
}

fn cut_parameter(parameter: &BigRational, upper: bool) -> Result<CutParameter, CapEdgeRefusal> {
    if parameter <= &BigRational::zero() || parameter >= &BigRational::one() {
        return Err(CapEdgeRefusal::SizeExceedsLocalLimit);
    }
    let parameter = if upper {
        BigRational::one() - parameter
    } else {
        parameter.clone()
    };
    let numerator =
        i128::try_from(parameter.numer()).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let denominator =
        i128::try_from(parameter.denom()).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    CutParameter::new(numerator, denominator).map_err(|_| CapEdgeRefusal::SizeExceedsLocalLimit)
}

fn map_metric_refusal(error: MetricFrameError) -> CapEdgeRefusal {
    match error {
        MetricFrameError::DegenerateAxis => CapEdgeRefusal::UnsupportedAffineBlock,
        MetricFrameError::SizeExceedsAxis => CapEdgeRefusal::SizeExceedsLocalLimit,
        MetricFrameError::ArithmeticOverflow => CapEdgeRefusal::ArithmeticOverflow,
        MetricFrameError::ApproximationUnavailable => CapEdgeRefusal::OffsetNotCertifiable,
    }
}

fn corner_point(
    block: &BracketBlock,
    edge_axis: usize,
    edge_upper: bool,
    wall_axis: usize,
    wall_upper: bool,
    cap_axis: usize,
    cap_upper: bool,
) -> Result<[i128; 3], CapEdgeRefusal> {
    let mut index = [0, 0, 0];
    index[edge_axis] = usize::from(edge_upper);
    index[wall_axis] = usize::from(wall_upper);
    index[cap_axis] = usize::from(cap_upper);
    euclidean_control(block, index)
}
