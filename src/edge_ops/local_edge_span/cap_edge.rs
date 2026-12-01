//! Exact cap-edge replacement for affine, right-angle prism spans.
//!
//! The source span is cut at the two physical setbacks. Its corner child is
//! replaced by a swept rational profile whose collapsed radial face is a
//! parameter singularity, not a physical boundary. The original boundary
//! patches are mapped to their surviving children; the profile sweep receives
//! a new design-face identity.

use std::collections::{BTreeMap, BTreeSet};

use num_integer::Roots;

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

use super::{selection::BlockEdgeSpan, tile::build_translation_tile};

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum CapEdgeRefusal {
    UnsupportedAffineBlock,
    UnsupportedSpan,
    MissingSourceFace,
    NonPythagoreanFrame,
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
}

/// Replace one straight cap edge of a single affine prism block.
///
/// The supported span has one cap side on parameter axis 2 and one lateral
/// side on parameter axis 0 or 1. The source cell must be a degree-(1,1,1)
/// affine prism with unit homogeneous weights and Pythagorean axis lengths.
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
    let wall_length = pythagorean_length(wall_vector)?;
    let cap_length = pythagorean_length(cap_vector)?;
    let edge_length = pythagorean_length(edge_vector)?;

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
    let wall_cut = cut_parameter(setback_wall, wall_length, wall_side.upper)?;
    let cap_cut = cut_parameter(setback_cap, cap_length, cap_side.upper)?;
    let profile = construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: TangentSegment {
            name: format!("wall-axis-{wall_axis}"),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 1, y: 0 },
            extent: Some(RationalLength::new(
                i128::try_from(wall_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?,
                1,
            )),
        },
        second: TangentSegment {
            name: format!("cap-axis-{cap_axis}"),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 0, y: 1 },
            extent: Some(RationalLength::new(
                i128::try_from(cap_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?,
                1,
            )),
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
        [
            0,
            i64::try_from(edge_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?,
        ],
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
    let tile = transform_tile(
        tile,
        origin,
        inward_wall,
        wall_length,
        inward_cap,
        cap_length,
        edge_numerator,
        wall_length
            .checked_mul(cap_length)
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
    )?;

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
        edge_length_mm: RationalMeasure {
            numerator: i128::try_from(edge_length)
                .map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?,
            denominator: 1,
        },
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

fn pythagorean_length(vector: [i128; 3]) -> Result<u128, CapEdgeRefusal> {
    let squared = vector.iter().try_fold(0_u128, |sum, value| {
        let magnitude = value.unsigned_abs();
        sum.checked_add(
            magnitude
                .checked_mul(magnitude)
                .ok_or(CapEdgeRefusal::ArithmeticOverflow)?,
        )
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)
    })?;
    let length = squared.sqrt();
    if length.checked_mul(length) != Some(squared) || length == 0 {
        return Err(CapEdgeRefusal::NonPythagoreanFrame);
    }
    Ok(length)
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

fn cut_parameter(
    setback: RationalLength,
    axis_length: u128,
    upper: bool,
) -> Result<CutParameter, CapEdgeRefusal> {
    let length = i128::try_from(axis_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let denominator = setback
        .denominator
        .checked_mul(length)
        .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
    let numerator = if upper {
        denominator
            .checked_sub(setback.numerator)
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?
    } else {
        setback.numerator
    };
    CutParameter::new(numerator, denominator).map_err(|_| CapEdgeRefusal::SizeExceedsLocalLimit)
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

fn transform_tile(
    mut tile: BracketBlock,
    origin: [i128; 3],
    wall_direction: [i128; 3],
    wall_length: u128,
    cap_direction: [i128; 3],
    cap_length: u128,
    edge_numerator: [i128; 3],
    frame_denominator: u128,
) -> Result<BracketBlock, CapEdgeRefusal> {
    let wall_length =
        i128::try_from(wall_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let cap_length = i128::try_from(cap_length).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let frame_denominator =
        i128::try_from(frame_denominator).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    let mut controls = Vec::with_capacity(tile.controls.len());
    for control in &tile.controls {
        let [x, y, z, weight] = control.map(i128::from);
        let scaled_wall = wall_length;
        let scaled_cap = cap_length;
        let world_weight = weight
            .checked_mul(frame_denominator)
            .ok_or(CapEdgeRefusal::ArithmeticOverflow)?;
        let transform_coordinate = |axis: usize| -> Result<i128, CapEdgeRefusal> {
            origin[axis]
                .checked_mul(world_weight)
                .and_then(|value| {
                    value.checked_add(
                        wall_direction[axis]
                            .checked_mul(scaled_cap)?
                            .checked_mul(x)?,
                    )
                })
                .and_then(|value| {
                    value.checked_add(
                        cap_direction[axis]
                            .checked_mul(scaled_wall)?
                            .checked_mul(y)?,
                    )
                })
                .and_then(|value| value.checked_add(edge_numerator[axis].checked_mul(z)?))
                .ok_or(CapEdgeRefusal::ArithmeticOverflow)
        };
        controls.push([
            transform_coordinate(0)?,
            transform_coordinate(1)?,
            transform_coordinate(2)?,
            world_weight,
        ]);
    }
    let normalized =
        normalize_homogeneous(&controls).map_err(|_| CapEdgeRefusal::ArithmeticOverflow)?;
    tile.controls = normalized
        .into_iter()
        .map(|control| {
            control
                .map(|value| i64::try_from(value).map_err(|_| CapEdgeRefusal::ArithmeticOverflow))
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| CapEdgeRefusal::ArithmeticOverflow)
        })
        .collect::<Result<Vec<[i64; 4]>, CapEdgeRefusal>>()?;
    Ok(tile)
}
