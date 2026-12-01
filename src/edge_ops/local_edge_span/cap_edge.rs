//! Exact cap-edge replacement for affine, right-angle prism spans.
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
    exact::normalize_homogeneous,
    incidence::BlockSide,
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, ProfileRefusal, RationalLength, TangentSegment, Vector2,
    },
    mapped_cut_propagation::{propagate_exact_cuts, CutParameter, CutRequest},
};

use super::{
    metric_frame::{
        contact_frame, length_interval, outward_scale_bounds, rational_measure_ceil,
        rational_measure_nearest, transform_tile_rational, MetricFrameError,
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
}

/// Replace one straight cap edge of a single affine prism block.
///
/// The supported span has one cap side on parameter axis 2 and one lateral
/// side on parameter axis 0 or 1. The source cell must be a degree-(1,1,1)
/// affine prism with unit homogeneous weights and orthogonal frame directions.
/// Nonmatching inputs are refused before a candidate is published.
pub fn construct_affine_cap_edge(
    block: &BracketBlock,
    source_faces: &[(BlockSide, String)],
    span: &BlockEdgeSpan,
    operation: &EdgeOperation,
    treatment_id: &str,
) -> Result<CapEdgeConstruction, CapEdgeRefusal> {
    if block.degrees != [1, 1, 1]
        || block.controls.len() != 8
        || block.controls.iter().any(|point| point[3] != 1)
    {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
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
            .ok_or(CapEdgeRefusal::MissingSourceFace)
    };
    let source_features = source_faces
        .iter()
        .filter(|(side, _)| side.block == block.id)
        .map(|(side, feature)| ((side.axis, side.upper), feature.clone()))
        .collect::<BTreeMap<_, _>>();
    if source_features.len() != 6 {
        return Err(CapEdgeRefusal::MissingSourceFace);
    }

    let wall_axis = wall_side.axis;
    let cap_axis = cap_side.axis;
    let edge_axis = span.parameter_axis;
    let wall_vector = axis_vector(block, wall_axis)?;
    let cap_vector = axis_vector(block, cap_axis)?;
    let edge_vector = axis_vector(block, edge_axis)?;

    let inward_wall = if wall_side.upper {
        negate(wall_vector)?
    } else {
        wall_vector
    };
    let inward_cap = if cap_side.upper {
        negate(cap_vector)?
    } else {
        cap_vector
    };
    let dot_wc = dot(inward_wall, inward_cap)?;
    let dot_we = dot(inward_wall, edge_vector)?;
    let dot_ce = dot(inward_cap, edge_vector)?;
    if dot_wc != 0 || dot_we != 0 || dot_ce != 0 {
        return Err(CapEdgeRefusal::NonOrthogonalFrame);
    }
    let edge_numerator = [
        inward_wall[1]
            .checked_mul(inward_cap[2])
            .and_then(|v| v.checked_sub(inward_wall[2].checked_mul(inward_cap[1])?))
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        inward_wall[2]
            .checked_mul(inward_cap[0])
            .and_then(|v| v.checked_sub(inward_wall[0].checked_mul(inward_cap[2])?))
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        inward_wall[0]
            .checked_mul(inward_cap[1])
            .and_then(|v| v.checked_sub(inward_wall[1].checked_mul(inward_cap[0])?))
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
    ];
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
    let wall_frame = contact_frame(wall_vector, &wall_distance).map_err(map_metric_refusal)?;
    let cap_frame = contact_frame(cap_vector, &cap_distance).map_err(map_metric_refusal)?;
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
    let tile = transform_tile_rational(
        tile,
        origin,
        inward_wall,
        &wall_frame.scale_per_mm,
        inward_cap,
        &cap_frame.scale_per_mm,
        edge_sweep_direction,
    )
    .map_err(map_metric_refusal)?;

    let edge_length_interval = length_interval(edge_vector).map_err(map_metric_refusal)?;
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
    let wall_scale_lower = &wall_frame.parameter * &wall_frame.length_lower / &wall_distance;
    let wall_scale_upper = &wall_frame.parameter * &wall_frame.length_upper / &wall_distance;
    let cap_scale_lower = &cap_frame.parameter * &cap_frame.length_lower / &cap_distance;
    let cap_scale_upper = &cap_frame.parameter * &cap_frame.length_upper / &cap_distance;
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
        inherited_faces.push((candidate_side.clone(), source_feature(&source_side)?));
        inherited_face_sources.push((candidate_side, source_side));
    }
    let [Some(tile_lower_source), Some(tile_upper_source)] = tile_end_sources else {
        return Err(CapEdgeRefusal::InvalidCandidate);
    };
    for (tile_upper, source_side) in [(false, tile_lower_source), (true, tile_upper_source)] {
        let candidate_side = BlockSide {
            block: tile.id.clone(),
            axis: 2,
            upper: tile_upper,
        };
        inherited_faces.push((candidate_side.clone(), source_feature(&source_side)?));
        inherited_face_sources.push((candidate_side, source_side));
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
        block: tile.id,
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
    })
}

fn axis_vector(block: &BracketBlock, axis: usize) -> Result<[i128; 3], CapEdgeRefusal> {
    let base = euclidean_control(block, [0, 0, 0])?;
    let mut end_index = [0, 0, 0];
    end_index[axis] = 1;
    let end = euclidean_control(block, end_index)?;
    let vector = subtract(end, base)?;
    if vector.iter().all(|value| *value == 0) {
        return Err(CapEdgeRefusal::UnsupportedAffineBlock);
    }
    for i in 0..=1 {
        for j in 0..=1 {
            for k in 0..=1 {
                let mut start = [i, j, k];
                start[axis] = 0;
                let mut finish = start;
                finish[axis] = 1;
                if subtract(
                    euclidean_control(block, finish)?,
                    euclidean_control(block, start)?,
                )? != vector
                {
                    return Err(CapEdgeRefusal::UnsupportedAffineBlock);
                }
            }
        }
    }
    Ok(vector)
}

fn euclidean_control(block: &BracketBlock, index: [usize; 3]) -> Result<[i128; 3], CapEdgeRefusal> {
    let control = block.controls[(index[0] * 2 + index[1]) * 2 + index[2]];
    if control[3] != 1 {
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
