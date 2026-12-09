//! Exact circular blind pockets in one untreated, single-span extrusion.
//!
//! The cut is constructed in the caller's exact orthonormal frame. Four
//! annular parents retain the original outer sides; four regular Coons
//! sectors and a regular quadrilateral core restore the material below the
//! floor. The polar centre is avoided, so every persistent parent has a
//! non-singular chart on its admitted domain.

mod fill;

use super::ring;
use super::{Result, ThroughCut};
use crate::constraint_system::Ratio;
use crate::exact::bezier::Q;
use crate::incidence::Orientation;
use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::nurbs_volume::{rational, NurbsVolume};
use fill::{disk_fill, DiskFill, PlanarPatch};
use num_traits::{One, Signed, Zero};

type H2 = [Q; 3];

#[derive(Clone, Debug, PartialEq)]
pub struct PocketFrame {
    /// Origin on the lower cap; the frame's normal points toward the upper cap.
    pub origin: [Q; 3],
    pub x_axis: [Q; 3],
    pub y_axis: [Q; 3],
    pub normal: [Q; 3],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PocketEntry {
    Lower,
    Upper,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CircularBlindPocket {
    pub contour: String,
    pub operation_id: String,
    pub entity: String,
    pub centre: [Q; 2],
    pub radius: Q,
    pub depth: Q,
    pub entry: PocketEntry,
}

#[derive(Clone, Debug, PartialEq)]
pub struct BlindPocketEdit {
    pub body: NurbsBody,
    pub replaced: String,
    pub created: Vec<String>,
    pub certified_cells: usize,
    pub construction: PocketConstruction,
}

/// Floor fill selected by the native blind-pocket constructor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PocketConstruction {
    CompactCoons,
    RegularNine { fallback_reason: &'static str },
}

/// Deterministic construction selection for differential validation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PocketConstructionMode {
    PreferCompact,
    CompactOnly,
    RegularOnly,
}

enum FloorGeometry {
    Compact {
        patch: PlanarPatch,
        certified_cells: usize,
    },
    Regular {
        fill: DiskFill,
        fallback_reason: &'static str,
    },
}

impl FloorGeometry {
    fn patches(&self) -> Vec<&PlanarPatch> {
        match self {
            Self::Compact { patch, .. } => vec![patch],
            Self::Regular { fill, .. } => fill.sectors.iter().chain([&fill.core]).collect(),
        }
    }

    fn certified_cells(&self) -> usize {
        match self {
            Self::Compact {
                certified_cells, ..
            } => *certified_cells,
            Self::Regular { fill, .. } => fill.certified_cells,
        }
    }

    fn construction(&self) -> PocketConstruction {
        match self {
            Self::Compact { .. } => PocketConstruction::CompactCoons,
            Self::Regular {
                fallback_reason, ..
            } => PocketConstruction::RegularNine {
                fallback_reason: fallback_reason,
            },
        }
    }

    fn fill_ids(&self, parent: &str, feature: &str) -> Vec<String> {
        match self {
            Self::Compact { .. } => vec![format!("{parent}.{feature}.floor-compact")],
            Self::Regular { .. } => fill_ids(parent, feature),
        }
    }
}

/// Construct a native blind pocket in one untreated quadrilateral prism.
pub fn blind_pocket(
    body: &NurbsBody,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
) -> Result<BlindPocketEdit> {
    blind_pocket_with_mode(body, pocket, frame, PocketConstructionMode::PreferCompact)
}

/// Construct a pocket with a forced path for comparative and regression tests.
pub fn blind_pocket_with_mode(
    body: &NurbsBody,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
    mode: PocketConstructionMode,
) -> Result<BlindPocketEdit> {
    validate_request(body, pocket, frame)?;
    let local = local_body(body, frame)?;
    let source = &local.parents[0];
    let breaks = super::super::native_cap::untreated_breaks(source)?;
    let (section, heights) = super::section(source, breaks.clone())?;
    let (fill, cavity) = intervals(&heights, pocket)?;
    let through = ThroughCut {
        contour: pocket.contour.clone(),
        operation_id: pocket.operation_id.clone(),
        entity: pocket.entity.clone(),
        centre: pocket.centre.clone(),
        radius: pocket.radius.clone(),
    };
    let ring_edit = super::through_cut(&local, &through)?;
    let fill_parameter = param_interval(source, &fill)?;
    let floor_parameter = match pocket.entry {
        PocketEntry::Upper => fill_parameter[1].clone(),
        PocketEntry::Lower => fill_parameter[0].clone(),
    };
    let ring_body = refine_ring_at_floor(&ring_edit.body, &ring_edit.created, &floor_parameter)?;
    let ring_patches = ring::ring(&section, &pocket.centre, &pocket.radius)?;
    let geometry = floor_geometry(
        &ring_patches,
        &section,
        &pocket.centre,
        &pocket.radius,
        &fill,
        &source.id,
        &pocket.contour,
        frame,
        mode,
    )?;
    finish_pocket(
        body, pocket, frame, source, &fill, &cavity, &ring_edit, &ring_body, geometry,
    )
}

fn finish_pocket(
    body: &NurbsBody,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
    source: &NurbsVolume,
    fill: &[Q; 2],
    cavity: &[Q; 2],
    ring_edit: &super::ThroughCutEdit,
    ring_body: &NurbsBody,
    geometry: FloorGeometry,
) -> Result<BlindPocketEdit> {
    let ring_ids = ring_edit.created.clone();
    let fill_ids = geometry.fill_ids(&source.id, &pocket.contour);
    let occupied = ring_edit
        .body
        .parents
        .iter()
        .any(|p| fill_ids.contains(&p.id));
    if occupied {
        return Err("through_cut_parent_name_taken");
    }
    let mut created = Vec::new();
    let mut parents = ring_body.parents.clone();
    for (patch, id) in geometry.patches().into_iter().zip(&fill_ids) {
        parents.push(extrude_patch(id, patch, &fill)?);
        created.push(id.clone());
    }
    let mut out = ring_body.clone();
    out.parents = parents;
    out.interfaces.extend(pocket_interfaces(
        &ring_ids,
        &fill_ids,
        &geometry,
        &param_interval(source, &fill)?,
    )?);
    out.boundary_regions = pocket_regions(
        body,
        &ring_body,
        &ring_ids,
        &fill_ids,
        pocket,
        &param_interval(source, &cavity)?,
    )?;
    out.validate_structure()?;
    out.validate_interface_orientation()
        .map_err(|_| "blind_pocket_interface_orientation_invalid")?;
    let mut world = out;
    for parent in &mut world.parents {
        *parent = world_volume(parent, frame)?;
    }
    world.validate_structure()?;
    Ok(BlindPocketEdit {
        body: world,
        replaced: body.parents[0].id.clone(),
        created: ring_ids.into_iter().chain(created).collect(),
        certified_cells: ring_edit.certified_cells + geometry.certified_cells(),
        construction: geometry.construction(),
    })
}

fn floor_geometry(
    ring_patches: &[ring::RingPatch],
    section: &ring::Section,
    centre: &[Q; 2],
    radius: &Q,
    fill_heights: &[Q; 2],
    source_id: &str,
    feature: &str,
    frame: &PocketFrame,
    mode: PocketConstructionMode,
) -> Result<FloorGeometry> {
    if mode != PocketConstructionMode::RegularOnly {
        match fill::compact_disk(ring_patches, centre, radius) {
            Ok((patch, certified_cells)) => {
                let id = format!("{source_id}.{feature}.floor-compact");
                match extrude_patch(&id, &patch, fill_heights)
                    .and_then(|candidate| world_volume(&candidate, frame).map(|_| candidate))
                {
                    Ok(_) => {
                        return Ok(FloorGeometry::Compact {
                            patch,
                            certified_cells,
                        });
                    }
                    Err("blind_pocket_coefficients_exceed_storage")
                    | Err("blind_pocket_frame_overflow")
                        if mode == PocketConstructionMode::PreferCompact =>
                    {
                        let fill = disk_fill(ring_patches, section, centre)?;
                        return Ok(FloorGeometry::Regular {
                            fill,
                            fallback_reason: "blind_pocket_compact_coefficients_exceed_storage",
                        });
                    }
                    Err(error) => return Err(error),
                }
            }
            Err(error) if mode == PocketConstructionMode::CompactOnly => {
                return Err(compact_failure_reason(error));
            }
            Err(error) => match compact_fallback_reason(&error) {
                Some(fallback_reason) => {
                    let fill = disk_fill(ring_patches, section, centre)?;
                    return Ok(FloorGeometry::Regular {
                        fill,
                        fallback_reason,
                    });
                }
                None => return Err(compact_failure_reason(error)),
            },
        }
    }
    Ok(FloorGeometry::Regular {
        fill: disk_fill(ring_patches, section, centre)?,
        fallback_reason: "forced_regular_comparison",
    })
}

fn compact_failure_reason(error: fill::CompactFailure) -> &'static str {
    match error {
        fill::CompactFailure::Candidate(reason) | fill::CompactFailure::Invariant(reason) => reason,
    }
}

fn compact_fallback_reason(error: &fill::CompactFailure) -> Option<&'static str> {
    match error {
        fill::CompactFailure::Candidate(reason) => Some(reason),
        fill::CompactFailure::Invariant(_) => None,
    }
}

fn refine_ring_at_floor(body: &NurbsBody, ring_ids: &[String], floor: &Q) -> Result<NurbsBody> {
    let knot = super::super::native::ratio(floor).map_err(|_| "blind_pocket_parameter_overflow")?;
    let mut refined = body.clone();
    for id in ring_ids {
        let parent = refined
            .parents
            .iter_mut()
            .find(|parent| parent.id == *id)
            .ok_or("blind_pocket_ring_parent_missing")?;
        *parent = parent
            .insert_knot(2, knot, 1)
            .map_err(|_| "blind_pocket_floor_knot_insertion_failed")?;
    }
    refined
        .validate_structure()
        .map_err(|_| "blind_pocket_floor_refinement_invalid")?;
    Ok(refined)
}

fn validate_request(
    body: &NurbsBody,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
) -> Result<()> {
    if !pocket.radius.is_positive() || !pocket.depth.is_positive() {
        return Err("blind_pocket_size");
    }
    if pocket.contour.is_empty() || pocket.operation_id.is_empty() || pocket.entity.is_empty() {
        return Err("blind_pocket_lineage_missing");
    }
    validate_frame(frame)?;
    body.validate_structure()
        .map_err(|_| "blind_pocket_input_invalid")?;
    if body.parents.len() != 1 || !body.interfaces.is_empty() || !body.embedded_edges.is_empty() {
        return Err("blind_pocket_requires_one_isolated_parent");
    }
    let parent = &body.parents[0];
    if parent.degrees != [1, 1, 1] || parent.shape != [2, 2, 2] {
        return Err("blind_pocket_parent_not_single_span_prism");
    }
    let weight = parent.controls[0][3];
    if parent.controls.iter().any(|control| control[3] != weight) {
        return Err("blind_pocket_parent_weights_not_constant");
    }
    Ok(())
}

pub(in crate::section_patches) fn validate_frame(frame: &PocketFrame) -> Result<()> {
    let dot = |a: &[Q; 3], b: &[Q; 3]| (0..3).map(|i| &a[i] * &b[i]).sum::<Q>();
    if dot(&frame.x_axis, &frame.x_axis) != Q::one()
        || dot(&frame.y_axis, &frame.y_axis) != Q::one()
        || dot(&frame.normal, &frame.normal) != Q::one()
        || !dot(&frame.x_axis, &frame.y_axis).is_zero()
        || !dot(&frame.x_axis, &frame.normal).is_zero()
        || !dot(&frame.y_axis, &frame.normal).is_zero()
    {
        return Err("blind_pocket_frame_not_orthonormal");
    }
    let cross = [
        &frame.x_axis[1] * &frame.y_axis[2] - &frame.x_axis[2] * &frame.y_axis[1],
        &frame.x_axis[2] * &frame.y_axis[0] - &frame.x_axis[0] * &frame.y_axis[2],
        &frame.x_axis[0] * &frame.y_axis[1] - &frame.x_axis[1] * &frame.y_axis[0],
    ];
    if dot(&cross, &frame.normal) != Q::one() {
        return Err("blind_pocket_frame_not_right_handed");
    }
    Ok(())
}

fn local_body(body: &NurbsBody, frame: &PocketFrame) -> Result<NurbsBody> {
    let mut out = body.clone();
    out.parents[0] = local_volume(&body.parents[0], frame)?;
    let domain = out.parents[0]
        .domain()
        .map_err(|_| "blind_pocket_parent_domain_invalid")?;
    if domain
        .iter()
        .any(|axis| axis != &[Ratio::zero(), Ratio::one()])
    {
        return Err("blind_pocket_parameter_domain_not_unit");
    }
    Ok(out)
}

pub(in crate::section_patches) fn local_volume(
    parent: &NurbsVolume,
    frame: &PocketFrame,
) -> Result<NurbsVolume> {
    let controls = parent
        .controls
        .iter()
        .map(|h| {
            let h = h.map(|value| Q::from_integer(value.into()));
            let relative: [Q; 3] = std::array::from_fn(|a| &h[a] - &frame.origin[a] * &h[3]);
            let project = |axis: &[Q; 3]| (0..3).map(|a| &relative[a] * &axis[a]).sum::<Q>();
            [
                project(&frame.x_axis),
                project(&frame.y_axis),
                project(&frame.normal),
                h[3].clone(),
            ]
        })
        .collect::<Vec<_>>();
    NurbsVolume::from_exact(
        parent.id.clone(),
        parent.degrees,
        parent.knots.clone(),
        parent.shape,
        &controls,
    )
    .map_err(|_| "blind_pocket_frame_overflow")
}

pub(in crate::section_patches) fn world_volume(
    parent: &NurbsVolume,
    frame: &PocketFrame,
) -> Result<NurbsVolume> {
    let controls = parent
        .controls
        .iter()
        .map(|h| {
            let h = h.map(|value| Q::from_integer(value.into()));
            let xyz: [Q; 3] = std::array::from_fn(|a| {
                &frame.origin[a] * &h[3]
                    + &frame.x_axis[a] * &h[0]
                    + &frame.y_axis[a] * &h[1]
                    + &frame.normal[a] * &h[2]
            });
            [xyz[0].clone(), xyz[1].clone(), xyz[2].clone(), h[3].clone()]
        })
        .collect::<Vec<_>>();
    NurbsVolume::from_exact(
        parent.id.clone(),
        parent.degrees,
        parent.knots.clone(),
        parent.shape,
        &controls,
    )
    .map_err(|_| "blind_pocket_frame_overflow")
}

fn intervals(heights: &[Q], pocket: &CircularBlindPocket) -> Result<([Q; 2], [Q; 2])> {
    if heights.len() != 2
        || !heights[0].is_zero()
        || heights[1] <= heights[0]
        || pocket.depth >= heights[1]
    {
        return Err("blind_pocket_depth_outside_parent");
    }
    let floor = match pocket.entry {
        PocketEntry::Upper => &heights[1] - &pocket.depth,
        PocketEntry::Lower => &heights[0] + &pocket.depth,
    };
    let fill = match pocket.entry {
        PocketEntry::Upper => [heights[0].clone(), floor.clone()],
        PocketEntry::Lower => [floor.clone(), heights[1].clone()],
    };
    let cavity = match pocket.entry {
        PocketEntry::Upper => [floor.clone(), heights[1].clone()],
        PocketEntry::Lower => [heights[0].clone(), floor.clone()],
    };
    Ok((fill, cavity))
}

fn param_interval(parent: &NurbsVolume, interval: &[Q; 2]) -> Result<[Q; 2]> {
    let lower = parent.controls[0];
    let upper = parent.controls[1];
    let heights = [
        Q::new(lower[2].into(), lower[3].into()),
        Q::new(upper[2].into(), upper[3].into()),
    ];
    if heights[0] == heights[1] {
        return Err("blind_pocket_parent_not_single_span_prism");
    }
    let domain = parent
        .domain()
        .map_err(|_| "blind_pocket_parent_domain_invalid")?[2];
    let start = rational(domain[0]);
    let end = rational(domain[1]);
    let map = |z: &Q| &start + (z - &heights[0]) * (&end - &start) / (&heights[1] - &heights[0]);
    Ok([map(&interval[0]), map(&interval[1])])
}

fn fill_ids(parent: &str, feature: &str) -> Vec<String> {
    (0..4)
        .map(|k| format!("{parent}.{feature}.floor-sector-{k}"))
        .chain(std::iter::once(format!("{parent}.{feature}.floor-core")))
        .collect()
}

fn extrude_patch(id: &str, patch: &PlanarPatch, heights: &[Q; 2]) -> Result<NurbsVolume> {
    let mut controls = Vec::with_capacity(patch.net.len() * 2);
    for point in &patch.net {
        for z in heights {
            controls.push([
                point[0].clone(),
                point[1].clone(),
                &point[2] * z,
                point[2].clone(),
            ]);
        }
    }
    let knots = [
        super::super::native::knots(&patch.breaks[0], patch.degrees[0])?,
        super::super::native::knots(&patch.breaks[1], patch.degrees[1])?,
        super::super::native::knots(&[Q::zero(), Q::one()], 1)?,
    ];
    NurbsVolume::from_exact(
        id.to_owned(),
        [patch.degrees[0], patch.degrees[1], 1],
        knots,
        [patch.shape[0], patch.shape[1], 2],
        &controls,
    )
    .map_err(|_| "blind_pocket_coefficients_exceed_storage")
}

fn side_region(
    id: &str,
    axis: usize,
    upper: bool,
    along: [Ratio; 2],
    height: [Ratio; 2],
) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: id.to_owned(),
        axis,
        upper,
        domain: [along, height],
    }
}

fn q_range(range: &[Q; 2]) -> Result<[Ratio; 2]> {
    Ok([
        super::super::native::ratio(&range[0]).map_err(|_| "blind_pocket_parameter_overflow")?,
        super::super::native::ratio(&range[1]).map_err(|_| "blind_pocket_parameter_overflow")?,
    ])
}

fn unit_range() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}

fn pocket_interfaces(
    ring_ids: &[String],
    fill_ids: &[String],
    geometry: &FloorGeometry,
    fill_parameter: &[Q; 2],
) -> Result<Vec<VolumeInterface>> {
    let ring_z = q_range(fill_parameter)?;
    let fill_z = unit_range();
    let mut out = Vec::new();
    match geometry {
        FloorGeometry::Compact { .. } => {
            let central_sides = [(1, false), (0, true), (1, true), (0, false)];
            for k in 0..4 {
                let along = ring::along_axis(k);
                let radial = 1 - along;
                out.push(VolumeInterface {
                    first: side_region(
                        &ring_ids[k],
                        radial,
                        !ring::outer_at_one(k),
                        unit_range(),
                        ring_z,
                    ),
                    second: side_region(
                        &fill_ids[0],
                        central_sides[k].0,
                        central_sides[k].1,
                        unit_range(),
                        fill_z,
                    ),
                    orientation: Orientation {
                        swap: false,
                        flip_first: false,
                        flip_second: false,
                    },
                });
            }
        }
        FloorGeometry::Regular { fill, .. } => {
            for k in 0..4 {
                let along = ring::along_axis(k);
                let radial = 1 - along;
                let ring_upper = !ring::outer_at_one(k);
                out.push(VolumeInterface {
                    first: side_region(&ring_ids[k], radial, ring_upper, unit_range(), ring_z),
                    second: side_region(
                        &fill_ids[k],
                        radial,
                        fill.sectors[k].arc_upper,
                        unit_range(),
                        fill_z,
                    ),
                    orientation: Orientation {
                        swap: false,
                        flip_first: fill.sectors[k].arc_reversed,
                        flip_second: false,
                    },
                });
            }
            out.extend(sector_seams(fill_ids, &fill.sectors, &fill_z));
            out.extend(core_interfaces(fill_ids, fill, &fill_z));
        }
    }
    Ok(out)
}

fn sector_seams(ids: &[String], sectors: &[PlanarPatch], z: &[Ratio; 2]) -> Vec<VolumeInterface> {
    let lines = [
        ((0, 0, false), (3, 1, false), false),
        ((0, 0, true), (1, 1, false), true),
        ((1, 1, true), (2, 0, true), false),
        ((2, 0, false), (3, 1, true), true),
    ];
    lines
        .into_iter()
        .map(|((a, axis_a, upper_a), (b, axis_b, upper_b), _)| {
            let upper_a = if sectors[a].arc_reversed {
                !upper_a
            } else {
                upper_a
            };
            let upper_b = if sectors[b].arc_reversed {
                !upper_b
            } else {
                upper_b
            };
            VolumeInterface {
                first: side_region(&ids[a], axis_a, upper_a, unit_range(), *z),
                second: side_region(&ids[b], axis_b, upper_b, unit_range(), *z),
                orientation: Orientation {
                    swap: false,
                    flip_first: sectors[a].arc_upper != sectors[b].arc_upper,
                    flip_second: false,
                },
            }
        })
        .collect()
}

fn core_interfaces(ids: &[String], geometry: &DiskFill, z: &[Ratio; 2]) -> Vec<VolumeInterface> {
    let sector_sides = [
        (1, !geometry.sectors[0].arc_upper),
        (0, !geometry.sectors[1].arc_upper),
        (1, !geometry.sectors[2].arc_upper),
        (0, !geometry.sectors[3].arc_upper),
    ];
    let core_sides = [(1, false), (0, true), (1, true), (0, false)];
    (0..4)
        .map(|k| VolumeInterface {
            first: side_region(
                &ids[k],
                sector_sides[k].0,
                sector_sides[k].1,
                unit_range(),
                *z,
            ),
            second: side_region(&ids[4], core_sides[k].0, core_sides[k].1, unit_range(), *z),
            orientation: Orientation {
                swap: false,
                flip_first: geometry.sectors[k].arc_reversed,
                flip_second: false,
            },
        })
        .collect()
}

fn pocket_regions(
    source_body: &NurbsBody,
    ring_body: &NurbsBody,
    ring_ids: &[String],
    fill_ids: &[String],
    pocket: &CircularBlindPocket,
    cavity_parameter: &[Q; 2],
) -> Result<Vec<DesignBoundaryRegion>> {
    let wall_feature = format!("feature/{}/wall", pocket.contour);
    let mut out = ring_body
        .boundary_regions
        .iter()
        .filter(|region| region.feature != wall_feature)
        .cloned()
        .collect::<Vec<_>>();
    let z = q_range(cavity_parameter)?;
    let lineage = object([
        ("operation_id", Json::String(pocket.operation_id.clone())),
        ("role", Json::String("blind_wall".into())),
        ("sketch_entity_id", Json::String(pocket.entity.clone())),
    ]);
    for k in 0..4 {
        let along = ring::along_axis(k);
        let radial = 1 - along;
        out.push(DesignBoundaryRegion {
            region: side_region(
                &ring_ids[k],
                radial,
                !ring::outer_at_one(k),
                unit_range(),
                z,
            ),
            feature: wall_feature.clone(),
            lineage: lineage.clone(),
            metadata: object([]),
        });
    }
    let opposite_upper = pocket.entry == PocketEntry::Lower;
    let source_id = &source_body.parents[0].id;
    let opposite = source_body
        .boundary_regions
        .iter()
        .filter(|region| {
            region.region.parent_id == *source_id
                && region.region.axis == 2
                && region.region.upper == opposite_upper
        })
        .collect::<Vec<_>>();
    if opposite.len() != 1 || opposite[0].region.domain != [unit_range(), unit_range()] {
        return Err("blind_pocket_cap_provenance_not_single_region");
    }
    let floor_upper = pocket.entry == PocketEntry::Upper;
    let floor_lineage = object([
        ("operation_id", Json::String(pocket.operation_id.clone())),
        ("role", Json::String("blind_floor".into())),
        ("sketch_entity_id", Json::String(pocket.entity.clone())),
    ]);
    for id in fill_ids {
        let mut cap = (*opposite[0]).clone();
        cap.region.parent_id = id.clone();
        out.push(cap);
        out.push(DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: id.clone(),
                axis: 2,
                upper: floor_upper,
                domain: [unit_range(), unit_range()],
            },
            feature: format!("feature/{}/floor", pocket.contour),
            lineage: floor_lineage.clone(),
            metadata: object([]),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{compact_fallback_reason, fill::CompactFailure};

    #[test]
    fn only_a_compact_candidate_failure_selects_the_regular_fallback() {
        assert_eq!(
            compact_fallback_reason(&CompactFailure::Candidate(
                "blind_pocket_compact_jacobian_negative"
            )),
            Some("blind_pocket_compact_jacobian_negative")
        );
        assert_eq!(
            compact_fallback_reason(&CompactFailure::Candidate(
                "blind_pocket_compact_jacobian_indeterminate"
            )),
            Some("blind_pocket_compact_jacobian_indeterminate")
        );
        assert_eq!(
            compact_fallback_reason(&CompactFailure::Invariant(
                "blind_pocket_compact_circle_identity_unavailable"
            )),
            None
        );
    }
}
