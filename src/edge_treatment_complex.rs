//! Selected edge treatments on affine hexahedral cells in a conforming complex.
//!
//! The operation replaces one affine tensor cell by the exact local prism
//! construction. Its two untouched end faces are checked by the global face
//! incidence audit after replacement. This is a generic cell-level operation;
//! curved edge fans and multi-edge vertex junctions require separate templates.

use crate::{
    bracket::BracketBlock,
    edge_treatment::{treat_orthogonal_prism_corner, EdgeTreatment, VolumeExpression},
    incidence::{enumerate_faces, BlockSide},
    spatial_certificate::{certify_spatial, CertificateStatus},
};
use std::collections::{BTreeMap, BTreeSet};

/// Audit the complete current geometry of a treated native operand. This schema
/// checks the stored incidence and exterior inventory. Constructive geometric
/// checks are replayed separately by `audited_operand_geometry`.
pub(crate) fn audit_treated_model(
    model: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::json::{object, Json};
    if model.field("schema")?.text()? != "audited_treated_block_complex_v1" {
        return Err("expected an audited treated block complex");
    }
    let mut keys = vec!["schema", "blocks", "topology", "design_faces"];
    if model.field("frame_origin_z_mm").is_ok() {
        frame_origin_z_mm(model)?;
        keys.push("frame_origin_z_mm");
    }
    model.keys(&keys)?;
    let blocks = crate::bracket_json::decode_blocks(model)?;
    if blocks.is_empty() {
        return Err("treated block complex is empty");
    }
    let incidence = enumerate_faces(&blocks).map_err(|_| "treated block incidence is invalid")?;
    if model.field("topology")? != &crate::bracket_json::topology(&incidence) {
        return Err("treated block topology does not match its geometry");
    }
    let mut actual_faces = BTreeSet::new();
    for face in model.field("design_faces")?.items()? {
        let block = face.field("block")?.text()?;
        let side = face.field("side")?.text()?;
        let feature = face.field("feature")?.text()?;
        if feature.is_empty() || !actual_faces.insert((block.to_owned(), side.to_owned())) {
            return Err("treated block exterior inventory has invalid provenance");
        }
    }
    let expected_faces: BTreeSet<_> = incidence
        .exterior
        .iter()
        .map(|side| {
            (
                side.block.clone(),
                format!("{}{}", ["u", "v", "w"][side.axis], u8::from(side.upper)),
            )
        })
        .collect();
    if actual_faces != expected_faces {
        return Err("treated block exterior inventory does not match its geometry");
    }
    Ok(object([
        ("status", Json::String("valid".into())),
        (
            "method",
            Json::String("replayed_audited_treated_block_complex".into()),
        ),
        ("blocks", Json::Number(blocks.len().to_string())),
        (
            "shared_faces",
            Json::Number(incidence.interfaces.len().to_string()),
        ),
        (
            "exterior_sides",
            Json::Number(incidence.exterior.len().to_string()),
        ),
    ]))
}

/// Replay the stored history before exposing the shell used for host selection.
pub fn audited_operand_shell(
    model: &crate::json::Json,
) -> Result<crate::boundary_shell::BoundaryShell, &'static str> {
    let geometry = audited_operand_geometry(model)?;
    verified_operand_shell(model, &geometry)
}

fn verified_operand_shell(
    input: &crate::json::Json,
    geometry: &crate::json::Json,
) -> Result<crate::boundary_shell::BoundaryShell, &'static str> {
    if geometry.field("schema")?.text()? == "audited_treated_block_complex_v1" {
        let report = audit_treated_model(geometry)?;
        crate::boundary_shell::shell_from_faces(
            geometry,
            &report,
            "replayed_audited_treated_block_complex",
        )
    } else {
        crate::boundary_shell::boundary_shell(input)
    }
}

fn treated_design_faces(
    incidence: &crate::incidence::Incidence,
    source: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::json::{object, Json};
    let previous = source
        .field("design_faces")?
        .items()?
        .iter()
        .map(|face| {
            Ok((
                (
                    face.field("block")?.text()?.to_owned(),
                    face.field("side")?.text()?.to_owned(),
                ),
                face.field("feature")?.clone(),
            ))
        })
        .collect::<Result<BTreeMap<_, _>, &'static str>>()?;
    Ok(Json::Array(
        incidence
            .exterior
            .iter()
            .map(|side| {
                let side_name = format!("{}{}", ["u", "v", "w"][side.axis], u8::from(side.upper));
                object([
                    ("block", Json::String(side.block.clone())),
                    ("side", Json::String(side_name.clone())),
                    (
                        "feature",
                        previous
                            .get(&(side.block.clone(), side_name.clone()))
                            .cloned()
                            .unwrap_or_else(|| {
                                Json::String(format!("native:{}:{side_name}", side.block))
                            }),
                    ),
                ])
            })
            .collect(),
    ))
}

/// A straight edge of an affine axis-aligned hexahedral cell.
///
/// `varying_axis` is the cell parameter/physical axis along the edge. For the
/// other two axes, `fixed_sides` selects the lower (`false`) or upper (`true`)
/// cell side. The entry for `varying_axis` must be `None`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CellEdge {
    pub varying_axis: usize,
    pub fixed_sides: [Option<bool>; 3],
}

/// Whole-complex result and its incidence counts after a selected edge edit.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeTreatmentComplexResult {
    pub blocks: Vec<BracketBlock>,
    pub interfaces: usize,
    pub exterior_sides: usize,
    pub replaced_block: String,
    pub removed_volume_mm3: VolumeExpression,
    pub common_length_denominator: i128,
}

/// Recover an axis-aligned affine box from a constant-weight tensor net.
/// Degree-elevated representations are admitted only when every Bernstein
/// control exactly matches the affine interpolation of its endpoint values.
pub(crate) fn affine_bounds(block: &BracketBlock) -> Result<[[i64; 2]; 3], &'static str> {
    let degrees = block.degrees;
    if degrees.contains(&0) {
        return Err("selected edge treatment requires a noncollapsed affine cell");
    }
    let shape = degrees.map(|degree| degree.checked_add(1));
    let [Some(nu), Some(nv), Some(nw)] = shape else {
        return Err("affine cell degree overflow");
    };
    if nu.checked_mul(nv).and_then(|n| n.checked_mul(nw)) != Some(block.controls.len()) {
        return Err("selected edge treatment requires a complete tensor cell");
    }

    let first = block.controls[0];
    let last = block.controls[block.controls.len() - 1];
    let weight = first[3];
    if weight <= 0 || block.controls.iter().any(|h| h[3] != weight) {
        return Err("selected edge treatment requires a common positive cell weight");
    }
    let mut bounds = [[0; 2]; 3];
    for axis in 0..3 {
        if first[axis] % weight != 0 || last[axis] % weight != 0 {
            return Err("selected edge treatment requires integral affine cell bounds");
        }
        bounds[axis] = [first[axis] / weight, last[axis] / weight];
        if bounds[axis][0] >= bounds[axis][1] {
            return Err("selected edge treatment requires an increasing Cartesian cell");
        }
    }
    // The Bernstein coefficients of an affine coordinate form an arithmetic
    // progression along its own axis and are constant along the other two.
    for (index, h) in block.controls.iter().enumerate() {
        let indices = [index / nw / nv, index / nw % nv, index % nw];
        for axis in 0..3 {
            let delta = i128::from(last[axis]) - i128::from(first[axis]);
            let offset = i128::from(h[axis]) - i128::from(first[axis]);
            if offset
                .checked_mul(degrees[axis] as i128)
                .ok_or("affine degree overflow")?
                != delta
                    .checked_mul(indices[axis] as i128)
                    .ok_or("affine degree overflow")?
            {
                return Err(NON_CARTESIAN_RAIL);
            }
        }
    }
    Ok(bounds)
}

fn map_back(
    blocks: &mut [BracketBlock],
    source_bounds: [[i64; 2]; 3],
    edge: CellEdge,
) -> Result<(), &'static str> {
    let a = edge.varying_axis;
    let transverse: Vec<_> = (0..3).filter(|&axis| axis != a).collect();
    let reverse_axis =
        (a == 1) ^ (edge.fixed_sides[transverse[0]] != edge.fixed_sides[transverse[1]]);
    for block in blocks {
        for h in &mut block.controls {
            let weight = i128::from(h[3]);
            let canonical = [i128::from(h[0]), i128::from(h[1]), i128::from(h[2])];
            let canonical_weight = weight;
            let mut physical = [0_i128; 3];
            // Canonical axes are (transverse[0], transverse[1], edge axis).
            for (canonical_axis, source_axis) in
                [transverse[0], transverse[1], a].into_iter().enumerate()
            {
                let value = canonical[canonical_axis];
                let mapped = if (source_axis == a && !reverse_axis)
                    || edge.fixed_sides[source_axis] == Some(true)
                {
                    i128::from(source_bounds[source_axis][0]) * canonical_weight + value
                } else {
                    i128::from(source_bounds[source_axis][1]) * canonical_weight - value
                };
                physical[source_axis] = mapped;
            }
            for axis in 0..3 {
                h[axis] = i64::try_from(physical[axis])
                    .map_err(|_| "mapped edge-treatment control exceeds i64")?;
            }
        }
    }
    Ok(())
}

/// Replace one selected axis-aligned affine cell edge by a rational chamfer
/// or fillet and audit the resulting conforming whole-face complex.
///
/// The operation is transactional: it returns no candidate unless every
/// resulting block has a valid spatial certificate and the face incidence
/// enumerator accepts the complete complex. Existing block IDs are preserved
/// except for the selected cell, which is replaced by two deterministic IDs.
pub fn treat_complex_cell_edge(
    source: &[BracketBlock],
    block_id: &str,
    edge: CellEdge,
    treatment: EdgeTreatment,
) -> Result<EdgeTreatmentComplexResult, &'static str> {
    if edge.varying_axis >= 3
        || edge.fixed_sides[edge.varying_axis].is_some()
        || (0..3).any(|axis| axis != edge.varying_axis && edge.fixed_sides[axis].is_none())
    {
        return Err("selected cell edge must specify two fixed sides and one varying axis");
    }
    let matches: Vec<_> = source
        .iter()
        .enumerate()
        .filter(|(_, b)| b.id == block_id)
        .collect();
    let [(index, block)] = matches.as_slice() else {
        return Err("selected edge block is missing or ambiguous");
    };
    let source_incidence = enumerate_faces(source)?;
    let bounds = affine_bounds(block)?;
    let transverse: Vec<_> = (0..3).filter(|&axis| axis != edge.varying_axis).collect();
    let canonical_bounds = [
        [0, bounds[transverse[0]][1] - bounds[transverse[0]][0]],
        [0, bounds[transverse[1]][1] - bounds[transverse[1]][0]],
        [
            0,
            bounds[edge.varying_axis][1] - bounds[edge.varying_axis][0],
        ],
    ];
    let local = treat_orthogonal_prism_corner(canonical_bounds, treatment)?;
    let removed_volume_mm3 = local.removed_volume_mm3;
    let common_length_denominator = local.common_length_denominator;
    let mut generated = local.blocks;
    for (slot, block) in generated.iter_mut().enumerate() {
        block.id = format!("{block_id}_treated_{slot}");
    }
    let generated_ids: BTreeSet<_> = generated.iter().map(|block| block.id.clone()).collect();
    let source_neighbors: BTreeSet<_> = source_incidence
        .interfaces
        .iter()
        .filter_map(|interface| {
            if interface.first.block == block_id {
                Some(interface.second.clone())
            } else if interface.second.block == block_id {
                Some(interface.first.clone())
            } else {
                None
            }
        })
        .collect();
    map_back(&mut generated, bounds, edge)?;
    let mut blocks = Vec::with_capacity(source.len() + generated.len() - 1);
    blocks.extend(source[..*index].iter().cloned());
    blocks.extend(generated);
    blocks.extend(source[*index + 1..].iter().cloned());

    for candidate in &blocks {
        let certificate =
            certify_spatial(candidate.degrees, &candidate.controls, Default::default());
        if certificate.status != CertificateStatus::Valid {
            return Err(
                "edge treatment complex contains a block without a positive closed-cube certificate",
            );
        }
    }
    let incidence = enumerate_faces(&blocks)?;
    let mut generated_neighbors = BTreeSet::<BlockSide>::new();
    let mut generated_internal = 0;
    for interface in &incidence.interfaces {
        let first_generated = generated_ids.contains(&interface.first.block);
        let second_generated = generated_ids.contains(&interface.second.block);
        match (first_generated, second_generated) {
            (true, true) => generated_internal += 1,
            (true, false) => {
                generated_neighbors.insert(interface.second.clone());
            }
            (false, true) => {
                generated_neighbors.insert(interface.first.clone());
            }
            (false, false) => {}
        }
    }
    if generated_internal != 1 || generated_neighbors != source_neighbors {
        return Err(
            "selected edge treatment requires conforming propagation across neighboring block faces",
        );
    }
    Ok(EdgeTreatmentComplexResult {
        blocks,
        interfaces: incidence.interfaces.len(),
        exterior_sides: incidence.exterior.len(),
        replaced_block: block_id.into(),
        removed_volume_mm3,
        common_length_denominator,
    })
}

/// Extracted spans of a fixed partition. Each tuple retains its source volume identity.
#[derive(Debug)]
pub struct TreatedColumn {
    /// Exact translation from the returned control nets to the input model frame.
    pub origin_z_mm: i64,
    /// Edited parent IDs and their assembled, multi-span tensor maps.
    pub nurbs: std::collections::BTreeMap<String, ColumnNurbs>,
    pub volumes: Vec<(String, Vec<BracketBlock>)>,
}

/// World height of the control-net origin. Existing schemas store world coordinates.
pub fn frame_origin_z_mm(model: &crate::json::Json) -> Result<i64, &'static str> {
    match model.field("frame_origin_z_mm") {
        Ok(value) => match model.field("schema")?.text()? {
            "audited_treated_block_complex_v1" | "selected_column_nurbs_local_frame_v1" => {
                value.number()
            }
            _ => Err("this model schema does not support an axial control frame"),
        },
        Err(_) => Ok(0),
    }
}

fn with_frame(mut model: crate::json::Json, z: i64) -> crate::json::Json {
    if z != 0 {
        if let crate::json::Json::Object(fields) = &mut model {
            fields.insert(
                "frame_origin_z_mm".into(),
                crate::json::Json::Number(z.to_string()),
            );
        }
    }
    model
}

fn world_origin(parent: &crate::json::Json, edit: &TreatedColumn) -> Result<i64, &'static str> {
    frame_origin_z_mm(parent)?
        .checked_add(edit.origin_z_mm)
        .ok_or("axial frame origin overflow")
}

/// Rebuild a top or bottom cap of a product extrusion after an exact inset.
/// `direction` returns a homogeneous XY displacement per millimetre in the
/// common `direction_denominator` scale. Only control rows with a nonzero
/// direction move; every parent remains a single logical volume with at most
/// two Bezier spans.
pub(crate) fn sweep_extruded_cap(
    source: &[BracketBlock],
    cap_z: i64,
    upper_cap: bool,
    size: crate::edge_treatment::RationalLength,
    direction_denominator: i64,
    round: bool,
    direction: &dyn Fn(&BracketBlock, [i64; 4]) -> [i128; 2],
) -> Result<TreatedColumn, &'static str> {
    sweep_extruded_cap_indexed(
        source,
        cap_z,
        upper_cap,
        size,
        direction_denominator,
        round,
        false,
        &|block, _, h| direction(block, h),
    )
}

pub(crate) fn sweep_extruded_cap_indexed(
    source: &[BracketBlock],
    cap_z: i64,
    upper_cap: bool,
    size: crate::edge_treatment::RationalLength,
    direction_denominator: i64,
    round: bool,
    allow_collapsed_boundary_rail: bool,
    direction: &dyn Fn(&BracketBlock, [usize; 3], [i64; 4]) -> [i128; 2],
) -> Result<TreatedColumn, &'static str> {
    if size.numerator <= 0
        || size.denominator <= 0
        || direction_denominator <= 0
        || source.is_empty()
    {
        return Err("invalid cap sweep dimensions");
    }
    let mut n = i128::from(size.numerator);
    let mut d = i128::from(size.denominator);
    let r = i128::from(direction_denominator);
    let mut g = n;
    let mut b = d;
    while b != 0 {
        (g, b) = (b, g % b);
    }
    n /= g;
    d /= g;
    let mut volumes = Vec::with_capacity(source.len());
    let mut nurbs = std::collections::BTreeMap::new();

    // Reduce a complete homogeneous net, never individual control points. A
    // common projective gauge change preserves the represented NURBS exactly
    // and can keep rational edits within the serialized i64 coefficient range.
    fn compact_net(net: Vec<[i128; 4]>) -> Result<Vec<[i64; 4]>, &'static str> {
        let gcd = |mut a: i128, mut b: i128| {
            while b != 0 {
                (a, b) = (b, a % b);
            }
            a.abs()
        };
        let divisor = net.iter().flatten().copied().fold(0_i128, gcd);
        if divisor == 0 {
            return Err("cap sweep has an empty homogeneous net");
        }
        net.into_iter()
            .map(|h| {
                let [x, y, z, w] = h.map(|v| i64::try_from(v / divisor).ok());
                Ok([
                    x.ok_or("cap sweep control exceeds i64 after exact gauge reduction")?,
                    y.ok_or("cap sweep control exceeds i64 after exact gauge reduction")?,
                    z.ok_or("cap sweep control exceeds i64 after exact gauge reduction")?,
                    w.ok_or("cap sweep control exceeds i64 after exact gauge reduction")?,
                ])
            })
            .collect()
    }

    for block in source {
        if block.controls.is_empty()
            || block
                .controls
                .iter()
                .all(|h| i128::from(h[2]) != i128::from(cap_z) * i128::from(h[3]))
        {
            volumes.push((block.id.clone(), vec![block.clone()]));
            continue;
        }
        if block.degrees[2] != 1
            || block.controls.len() != (block.degrees[0] + 1) * (block.degrees[1] + 1) * 2
        {
            return Err("cap sweep requires an axial product extrusion");
        }
        let [px, py, _] = block.degrees;
        let at = |i: usize, j: usize, k: usize| block.controls[(i * (py + 1) + j) * 2 + k];
        let base_z = block.controls[0][2] / block.controls[0][3];
        let top_z = block.controls[1][2] / block.controls[1][3];
        let mut sloped = false;
        for i in 0..=px {
            for j in 0..=py {
                let a = at(i, j, 0);
                let b = at(i, j, 1);
                sloped |= a[..2] != b[..2];
                if a[3] != b[3]
                    || i128::from(a[2]) != i128::from(base_z) * i128::from(a[3])
                    || i128::from(b[2]) != i128::from(top_z) * i128::from(b[3])
                {
                    return Err("cap sweep source is not an exact axial extrusion");
                }
            }
        }
        let cap_plane = if upper_cap { top_z } else { base_z };
        if cap_plane != cap_z {
            volumes.push((block.id.clone(), vec![block.clone()]));
            continue;
        }
        let cut = i128::from(cap_z)
            .checked_mul(d)
            .and_then(|v| {
                if upper_cap {
                    v.checked_sub(n)
                } else {
                    v.checked_add(n)
                }
            })
            .ok_or("cap sweep coordinate overflow")?;
        if (upper_cap && cut <= i128::from(base_z) * d)
            || (!upper_cap && cut >= i128::from(top_z) * d)
        {
            return Err("cap sweep depth must fit strictly inside the top layer");
        }

        // With an earlier chamfer the XY control columns can lean while the
        // cap remains planar. Restrict those columns at the physical setback
        // by linear interpolation in height, preserving the previous slope.
        let height = i128::from(top_z) - i128::from(base_z);
        if height <= 0 {
            return Err("cap sweep requires increasing axial coordinates");
        }
        let gauge = if sloped { height } else { 1 };
        let row_at = |a: [i64; 4],
                      b: [i64; 4],
                      z_num: i128,
                      z_den: i128|
         -> Result<[i128; 4], &'static str> {
            let mut row = [0; 4];
            for axis in 0..2 {
                let base = i128::from(a[axis])
                    .checked_mul(z_den)
                    .and_then(|v| v.checked_mul(gauge));
                let delta = i128::from(b[axis]) - i128::from(a[axis]);
                let along = (z_num - i128::from(base_z) * z_den).checked_mul(delta);
                row[axis] = base
                    .zip(along)
                    .and_then(|(v, w)| v.checked_add(w))
                    .and_then(|v| v.checked_mul(r))
                    .ok_or("cap sweep coordinate overflow")?;
            }
            let weight = i128::from(a[3])
                .checked_mul(r)
                .and_then(|v| v.checked_mul(gauge))
                .ok_or("cap sweep weight overflow")?;
            row[2] = weight
                .checked_mul(z_num)
                .ok_or("cap sweep height overflow")?;
            row[3] = weight
                .checked_mul(z_den)
                .ok_or("cap sweep weight overflow")?;
            Ok(row)
        };
        // Preserve the lower part of the original extrusion exactly. The
        // rational cut is represented by a common positive homogeneous scale.
        let mut base = Vec::with_capacity(block.controls.len());
        for i in 0..=px {
            for j in 0..=py {
                let a = at(i, j, 0);
                let z_ends = if upper_cap {
                    [i128::from(base_z) * d, cut]
                } else {
                    [cut, i128::from(top_z) * d]
                };
                for z_num in z_ends {
                    base.push(row_at(a, at(i, j, 1), z_num, d)?);
                }
            }
        }
        let base_block = BracketBlock {
            id: format!("{}#{}", block.id, if upper_cap { 0 } else { 1 }),
            degrees: block.degrees,
            controls: compact_net(base)?,
        };

        let top_degree = if round { 2 } else { 1 };
        let profile_weights: &[i128] = match (round, upper_cap) {
            (true, true) => &[1, 1, 2],
            (true, false) => &[2, 1, 1],
            (false, _) => &[1, 1],
        };
        let mut top = Vec::with_capacity((px + 1) * (py + 1) * (top_degree + 1));
        for i in 0..=px {
            for j in 0..=py {
                let a = at(i, j, 0);
                let b = at(i, j, 1);
                let cap_index = usize::from(upper_cap);
                let disp = direction(block, [i, j, cap_index], at(i, j, cap_index));
                if disp != [0, 0] && a[..2] != b[..2] {
                    return Err("selected wall has a previous slope and needs an oblique setback");
                }
                for (k, &weight_factor) in profile_weights.iter().enumerate() {
                    let cap = i128::from(cap_z) * d;
                    let z_numerator = match (round, upper_cap, k) {
                        (true, true, 0) => cut,
                        (true, true, 1) => cap,
                        (true, true, _) => 2 * cap,
                        (true, false, 0) => 2 * cap,
                        (true, false, 1) => cap,
                        (true, false, _) => cut,
                        (false, true, 0) => cut,
                        (false, true, _) => cap,
                        (false, false, 0) => cap,
                        (false, false, _) => cut,
                    };
                    let mut h = row_at(a, b, z_numerator, d * weight_factor)?;
                    if (upper_cap && k == top_degree) || (!upper_cap && k == 0) {
                        for axis in 0..2 {
                            h[axis] = disp[axis]
                                .checked_mul(n * weight_factor)
                                .and_then(|v| v.checked_mul(gauge))
                                .and_then(|v| h[axis].checked_add(v))
                                .ok_or("cap sweep coordinate overflow")?;
                        }
                    }
                    top.push(h);
                }
            }
        }
        let mut degrees = block.degrees;
        degrees[2] = top_degree;
        let top_block = BracketBlock {
            id: format!("{}#{}", block.id, if upper_cap { 1 } else { 0 }),
            degrees,
            controls: compact_net(top)?,
        };
        let spans = if upper_cap {
            vec![base_block, top_block]
        } else {
            vec![top_block, base_block]
        };
        let joined = column_nurbs(&spans, 2)?;
        for (span_index, span) in spans.iter().enumerate() {
            let mut proof_net = span.controls.clone();
            if ((upper_cap && span_index == 1) || (!upper_cap && span_index == 0)) && round {
                // The exact circle parameter has zero axial speed only at its
                // final endpoint. Certify the unchanged XY determinant using
                // a unit axial extrusion, then use the explicit positive
                // derivative 2r(1-t²)/(1+t²)² on the open interval.
                for (slot, h) in proof_net.iter_mut().enumerate() {
                    let k = slot % (top_degree + 1);
                    h[2] = i64::try_from(i128::from(h[3]) * k as i128)
                        .map_err(|_| "cap sweep proof control exceeds i64")?;
                }
            }
            let certificate = certify_spatial(span.degrees, &proof_net, Default::default());
            if certificate.status != CertificateStatus::Valid {
                let inherited = crate::spatial_certificate::stationary_cap_faces(
                    block.degrees,
                    &block.controls,
                );
                if inherited.is_empty() {
                    crate::spatial_certificate::certify_boundary_rails(span.degrees, &proof_net)?;
                } else {
                    if allow_collapsed_boundary_rail {
                        crate::spatial_certificate::certify_inherited_stationary_faces_with_boundary_rail(
                            span.degrees, &proof_net, &inherited,
                        )?;
                    } else {
                        crate::spatial_certificate::certify_inherited_stationary_faces(
                            span.degrees,
                            &proof_net,
                            &inherited,
                        )?;
                    }
                }
            }
        }
        nurbs.insert(block.id.clone(), joined);
        volumes.push((block.id.clone(), spans));
    }
    let indexed: Vec<_> = volumes
        .iter()
        .flat_map(|(parent, spans)| {
            spans.iter().enumerate().map(move |(index, span)| {
                let mut cell = span.clone();
                cell.id = format!("{parent}#{index}");
                cell
            })
        })
        .collect();
    crate::fixed_span_topology::verify(source, &indexed)?;
    Ok(TreatedColumn {
        volumes,
        nurbs,
        origin_z_mm: 0,
    })
}

/// Sweep an equal-distance treatment over the entire connected column of box
/// cells. The backing face opposite the inset direction must be exterior.
/// In the curved span the transverse abscissa is strictly increasing inside:
/// On the arc x/r = 2t/(1+t²). On the backing face the middle pole
/// lies halfway across the strip, giving positive speed at both ends.
/// Between them x increases along each row and decreases toward the backing
/// face, while height increases toward that face and along the arc. Thus
/// the planar determinant is positive except on the terminal contact rail.
pub fn treat_through_edge(
    source: &[BracketBlock],
    seed: &str,
    edge: CellEdge,
    treatment: EdgeTreatment,
) -> Result<TreatedColumn, &'static str> {
    let radius = match treatment {
        EdgeTreatment::Fillet { radius } => radius,
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } if setback_x == setback_y => setback_x,
        _ => return Err("column requires equal setbacks"),
    };
    let r = i128::from(radius.numerator);
    let d = i128::from(radius.denominator);
    let a = edge.varying_axis;
    if r <= 0 || d <= 0 || a >= 3 || (0..3).any(|i| edge.fixed_sides[i].is_none() != (i == a)) {
        return Err("invalid column edge or dimension");
    }
    let inc = enumerate_faces(source)?;
    let seed_block = source.iter().find(|b| b.id == seed).ok_or("missing seed")?;
    let section = affine_bounds(seed_block)?;
    let mut column = BTreeSet::from([seed.to_string()]);
    let mut queue = vec![seed.to_string()];
    let mut axial_pairs = 0;
    while let Some(id) = queue.pop() {
        for f in &inc.interfaces {
            let (s, n) = if f.first.block == id {
                (&f.first, &f.second)
            } else if f.second.block == id {
                (&f.second, &f.first)
            } else {
                continue;
            };
            if s.axis != a {
                continue;
            }
            if n.axis != a || n.upper == s.upper {
                return Err("unsupported column transition");
            }
            if s.upper {
                axial_pairs += 1
            }
            if column.insert(n.block.clone()) {
                let b = affine_bounds(
                    source
                        .iter()
                        .find(|b| b.id == n.block)
                        .ok_or("unknown neighbor")?,
                )?;
                if (0..3).any(|i| i != a && b[i] != section[i]) {
                    return Err("column changes section");
                }
                queue.push(n.block.clone());
            }
        }
    }
    let external = |axis, upper| {
        column.iter().all(|id| {
            inc.exterior.contains(&BlockSide {
                block: id.clone(),
                axis,
                upper,
            })
        })
    };
    let axes: Vec<_> = (0..3).filter(|&i| i != a).collect();
    for &i in &axes {
        if !external(i, edge.fixed_sides[i].unwrap()) {
            return Err("edge is internal");
        }
        if (i128::from(section[i][1]) - i128::from(section[i][0])) * d <= r {
            return Err("treatment exceeds section");
        }
    }
    let y = *axes
        .iter()
        .find(|&&i| external(i, !edge.fixed_sides[i].unwrap()))
        .ok_or("backing side requires trace propagation")?;
    let x = axes[usize::from(axes[0] == y)];
    let round = matches!(treatment, EdgeTreatment::Fillet { .. });
    let mut nurbs = std::collections::BTreeMap::new();
    let mut volumes = Vec::new();
    for b in source {
        if !column.contains(&b.id) {
            volumes.push((b.id.clone(), vec![b.clone()]));
            continue;
        }
        let bounds = affine_bounds(b)?;
        let corner =
            |i: usize| i128::from(bounds[i][usize::from(edge.fixed_sides[i].unwrap())]) * d;
        let sign = |i: usize| {
            if edge.fixed_sides[i] == Some(true) {
                -1_i128
            } else {
                1
            }
        };
        let mut spans = Vec::new();
        for strip in [false, true] {
            let mut deg = [1; 3];
            if strip && round {
                deg[x] = 2
            }
            let mut controls = Vec::new();
            for i in 0..=deg[0] {
                for j in 0..=deg[1] {
                    for k in 0..=deg[2] {
                        let q = [i, j, k];
                        let t = if edge.fixed_sides[x] == Some(true) {
                            q[x]
                        } else {
                            deg[x] - q[x]
                        };
                        let inset = q[y] == usize::from(edge.fixed_sides[y].unwrap());
                        let w = if strip && round && t == 2 { 2 } else { 1 };
                        let mut p = [0_i128; 4];
                        p[3] = d * w;
                        p[a] = i128::from(bounds[a][q[a]]) * p[3];
                        p[x] = if !strip && t == 0 {
                            i128::from(bounds[x][q[x]]) * d
                        } else {
                            corner(x) * w + if !strip || t == 0 { sign(x) * r * w } else { 0 }
                        };
                        p[y] = i128::from(bounds[y][q[y]]) * p[3]
                            + if strip && inset && t == deg[x] {
                                sign(y) * r * w
                            } else {
                                0
                            };
                        let mut h = [0; 4];
                        for c in 0..4 {
                            let mut value = p[c].checked_mul(2).ok_or("column control overflow")?;
                            if c == x && strip && round && !inset && t == 1 {
                                value = value
                                    .checked_add(sign(x) * r)
                                    .ok_or("column control overflow")?;
                            }
                            h[c] = i64::try_from(value).map_err(|_| "column control overflow")?;
                        }
                        controls.push(h);
                    }
                }
            }
            spans.push(BracketBlock {
                id: format!("{}:span{}", b.id, usize::from(strip)),
                degrees: deg,
                controls,
            });
        }
        nurbs.insert(b.id.clone(), column_nurbs(&spans, x)?);
        volumes.push((b.id.clone(), spans));
    }
    let flat: Vec<_> = volumes
        .iter()
        .flat_map(|(_, s)| s.iter().cloned())
        .collect();
    let out = enumerate_faces(&flat)?;
    if out.interfaces.len() != inc.interfaces.len() + column.len() + axial_pairs {
        return Err("column trace mismatch");
    }
    Ok(TreatedColumn {
        volumes,
        nurbs,
        origin_z_mm: 0,
    })
}

fn rail_chain_covers_exterior(
    shell: &crate::boundary_shell::BoundaryShell,
    rail: &BTreeSet<usize>,
    fixed_axis: usize,
    varying_axis: usize,
) -> bool {
    use std::cmp::Ordering;

    fn compare_coordinate(a: &[i128; 4], b: &[i128; 4], axis: usize) -> Ordering {
        (a[axis] * b[3]).cmp(&(b[axis] * a[3]))
    }

    fn same_point(a: &[i128; 4], b: &[i128; 4]) -> bool {
        (0..3).all(|axis| a[axis] * b[3] == b[axis] * a[3])
    }

    if rail.is_empty() || fixed_axis >= 2 || varying_axis >= 2 || fixed_axis == varying_axis {
        return false;
    }
    let Some((&first, &last)) = shell
        .vertices
        .iter()
        .min_by(|a, b| compare_coordinate(a, b, varying_axis))
        .zip(
            shell
                .vertices
                .iter()
                .max_by(|a, b| compare_coordinate(a, b, varying_axis)),
        )
    else {
        return false;
    };

    let mut segments = Vec::with_capacity(rail.len());
    for &index in rail {
        let Some(edge) = shell.edges.get(index) else {
            return false;
        };
        let Some(a) = shell.vertices.get(edge.vertices[0]) else {
            return false;
        };
        let Some(b) = shell.vertices.get(edge.vertices[1]) else {
            return false;
        };
        if a[3] <= 0
            || b[3] <= 0
            || a[fixed_axis] != 0
            || b[fixed_axis] != 0
            || a[2] != 40 * a[3]
            || b[2] != 40 * b[3]
        {
            return false;
        }
        let forward = compare_coordinate(a, b, varying_axis) != Ordering::Greater;
        let mut previous = *a;
        for control in &edge.controls {
            if control[3] <= 0
                || control[fixed_axis] != 0
                || i128::from(control[2]) != 40 * i128::from(control[3])
            {
                return false;
            }
            let current = [
                i128::from(control[0]),
                i128::from(control[1]),
                i128::from(control[2]),
                i128::from(control[3]),
            ];
            if (forward
                && compare_coordinate(&previous, &current, varying_axis) == Ordering::Greater)
                || (!forward
                    && compare_coordinate(&previous, &current, varying_axis) == Ordering::Less)
            {
                return false;
            }
            previous = current;
        }
        let control_start = edge.controls[0].map(i128::from);
        let control_end = edge.controls.last().unwrap().map(i128::from);
        if !same_point(&control_start, a) || !same_point(&control_end, b) {
            return false;
        }
        let (lo, hi) = if forward {
            (edge.vertices[0], edge.vertices[1])
        } else {
            (edge.vertices[1], edge.vertices[0])
        };
        segments.push((lo, hi));
    }
    segments.sort_by(|(a, _), (b, _)| {
        compare_coordinate(&shell.vertices[*a], &shell.vertices[*b], varying_axis)
    });
    if compare_coordinate(&shell.vertices[segments[0].0], &first, varying_axis) != Ordering::Equal
        || compare_coordinate(
            &shell.vertices[segments.last().unwrap().1],
            &last,
            varying_axis,
        ) != Ordering::Equal
    {
        return false;
    }
    segments.windows(2).all(|pair| pair[0].1 == pair[1].0)
}

#[path = "edge_cap_chain.rs"]
mod edge_cap_chain;

fn edited_cap_on_parent(
    root: &crate::json::Json,
    current: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<Option<TreatedColumn>, &'static str> {
    if current.field("schema")?.text()? != "audited_treated_block_complex_v1" {
        return Ok(None);
    }
    let shell = verified_operand_shell(current, current)?;
    let selection = parse_treatment_selection(request.field("selection")?)?;
    let plan = crate::edge_treatment_plan::resolve_edge_selection(&shell, selection)?;
    let origin = frame_origin_z_mm(current)?;
    let Some(rail) = edge_cap_chain::inherited_return(
        root,
        &shell,
        &plan.edges,
        origin,
        request_tangent_chain(request)?,
    ) else {
        return Ok(None);
    };
    let h = shell.edges[plan.edges[0]].controls[0];
    if h[3] <= 0 || h[2] % h[3] != 0 {
        return Err("cap height is not integral in the current coordinate frame");
    }
    let z = h[2] / h[3];
    let [n, d] = request.field("size_mm")?.items()? else {
        return Err("expected rational size");
    };
    let size = crate::edge_treatment::RationalLength {
        numerator: n.number()?,
        denominator: d.number()?,
    };
    let blocks = crate::bracket_json::decode_blocks(current)?;
    let round = request.field("operation")?.text()? == "fillet";
    sweep_extruded_cap(&blocks, z, rail.upper, size, rail.radius, round, &|_, h| {
        rail.direction(h)
    })
    .map(Some)
}

fn selected_cap_sweep(
    model: &crate::json::Json,
    shell: &crate::boundary_shell::BoundaryShell,
    edges: &[usize],
    picked_edges: Option<&[usize]>,
    source: &[BracketBlock],
    treatment: EdgeTreatment,
    tangent_chain: bool,
) -> Option<Result<TreatedColumn, &'static str>> {
    use crate::edge_treatment_return::CircularReturn;
    if !matches!(
        model.field("schema").ok()?.text().ok()?,
        "filleted_bracket_v1" | "parameterized_bracket_v1"
    ) {
        return None;
    }
    let mut x_rail = false;
    let mut y_rail = false;
    let mut return_edges = Vec::new();
    let mut selected_x = BTreeSet::new();
    let mut selected_y = BTreeSet::new();
    let rail_picks = picked_edges.unwrap_or(edges);
    let on_plane = |edge: &crate::boundary_shell::ShellEdge, axis: usize| {
        edge.controls
            .iter()
            .all(|h| h[3] > 0 && h[axis] == 0 && i128::from(h[2]) == 40 * i128::from(h[3]))
    };
    for &index in rail_picks {
        let edge = shell.edges.get(index)?;
        if on_plane(edge, 0) {
            x_rail = true;
            selected_x.insert(index);
        } else if on_plane(edge, 1) {
            y_rail = true;
            selected_y.insert(index);
        }
    }
    for &index in edges {
        let edge = shell.edges.get(index)?;
        if !on_plane(edge, 0) && !on_plane(edge, 1) {
            return_edges.push(index);
        }
    }
    let full_x: BTreeSet<_> = shell
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, edge)| {
            edge.controls
                .iter()
                .all(|h| h[3] > 0 && h[0] == 0 && i128::from(h[2]) == 40 * i128::from(h[3]))
                .then_some(i)
        })
        .collect();
    let full_y: BTreeSet<_> = shell
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, edge)| {
            edge.controls
                .iter()
                .all(|h| h[3] > 0 && h[1] == 0 && i128::from(h[2]) == 40 * i128::from(h[3]))
                .then_some(i)
        })
        .collect();
    if tangent_chain {
        if x_rail
            && (!rail_chain_covers_exterior(shell, &full_x, 0, 1) || !selected_x.is_subset(&full_x))
        {
            return Some(Err(
                "selected tangent chain is not the complete matched exterior rail",
            ));
        }
        if y_rail
            && (!rail_chain_covers_exterior(shell, &full_y, 1, 0) || !selected_y.is_subset(&full_y))
        {
            return Some(Err(
                "selected tangent chain is not the complete matched exterior rail",
            ));
        }
    } else if (x_rail && selected_x != full_x) || (y_rail && selected_y != full_y) {
        return Some(Err(
            "strict selection must include every segment of the matched exterior rail",
        ));
    }
    let circular = if return_edges.is_empty() {
        None
    } else {
        CircularReturn::identify(model, shell, &return_edges).or_else(|| {
            tangent_chain
                .then(|| edge_cap_chain::inherited_return(model, shell, &return_edges, 0, true))
                .flatten()
        })
    };
    if !x_rail && !y_rail && circular.is_none() {
        return None;
    }
    if !return_edges.is_empty() && circular.is_none() {
        return None;
    }
    let upper = circular.as_ref().is_none_or(|c| c.upper);
    if (x_rail || y_rail) && !upper {
        return Some(Err("top rails cannot be combined with a lower return"));
    }
    let cap_z = if upper { 40 } else { 0 };
    let (size, round) = match treatment {
        EdgeTreatment::Fillet { radius } => (radius, true),
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } if setback_x == setback_y => (setback_x, false),
        EdgeTreatment::Chamfer { .. } => {
            return Some(Err("cap sweep currently requires equal chamfer setbacks"));
        }
    };
    let direction_denominator = circular.as_ref().map_or_else(
        || if x_rail || y_rail { 2_i64 } else { 1_i64 },
        |c| c.radius,
    );
    let corner_elbow_midpoint = |block: &BracketBlock, axis: usize| -> Option<i64> {
        if axis >= 2 || block.degrees[0] != 2 || block.degrees[1] != 1 {
            return None;
        }
        let fixed = 1 - axis;
        let mut rail_coordinates = BTreeSet::new();
        for h in &block.controls {
            if h[3] <= 0 || h[fixed] != 0 || h[axis] % h[3] != 0 {
                continue;
            }
            rail_coordinates.insert(h[axis] / h[3]);
        }
        let coordinates: Vec<_> = rail_coordinates.into_iter().collect();
        let [0, midpoint, anchor] = coordinates.as_slice() else {
            return None;
        };
        if *midpoint <= 0 || 2 * midpoint != *anchor {
            return None;
        }
        if !block.controls.iter().all(|h| {
            h[3] > 0
                && i128::from(h[0]) >= 0
                && i128::from(h[0]) <= i128::from(*anchor) * i128::from(h[3])
                && i128::from(h[1]) >= 0
                && i128::from(h[1]) <= i128::from(*anchor) * i128::from(h[3])
        }) {
            return None;
        }
        Some(*midpoint)
    };
    let direction = |block: &BracketBlock, h: [i64; 4]| {
        let mut v = [0_i128; 2];
        let w = i128::from(h[3]);
        let full = i128::from(direction_denominator) * w;
        let half = full / 2;
        if x_rail {
            if h[0] == 0 {
                v[0] += full;
            } else if corner_elbow_midpoint(block, 0)
                .is_some_and(|midpoint| i128::from(h[0]) == i128::from(midpoint) * w)
                && h[1] == 0
            {
                // The quadratic bridge row between the selected outside rail
                // and the untouched inner arc must move halfway. Moving only
                // its endpoint collapses the elbow chart at r=7 mm.
                v[0] += half;
            }
        }
        if y_rail {
            if h[1] == 0 {
                v[1] += full;
            } else if corner_elbow_midpoint(block, 1)
                .is_some_and(|midpoint| i128::from(h[1]) == i128::from(midpoint) * w)
                && h[0] == 0
            {
                v[1] += half;
            }
        }
        if let Some(c) = &circular {
            let q = c.direction(h);
            v[0] += q[0];
            v[1] += q[1];
        }
        v
    };
    let run = |cells: &[BracketBlock], z| {
        sweep_extruded_cap(
            cells,
            z,
            upper,
            size,
            direction_denominator,
            round,
            &direction,
        )
    };
    let result = run(source, cap_z);
    if !matches!(
        result,
        Err("cap sweep control exceeds i64 after exact gauge reduction")
    ) || cap_z == 0
    {
        return Some(result);
    }
    // Exact translation changes neither the rational surface nor its derivatives.
    // Apply one common frame to every block so interfaces keep the same control nets.
    Some((|| {
        let mut local = source.to_vec();
        for block in &mut local {
            for h in &mut block.controls {
                h[2] = i64::try_from(i128::from(h[2]) - i128::from(cap_z) * i128::from(h[3]))
                    .map_err(|_| "source does not fit the local axial frame")?;
            }
        }
        let mut edited = run(&local, 0)?;
        edited.origin_z_mm = cap_z;
        Ok(edited)
    })())
}

/// Resolve a design face, edge or vertex on an audited model and edit all
/// incident physical crease chains atomically. Disjoint columns may be edited
/// together. Intersecting treatment bands require a vertex junction.
pub fn treat_model_selection(
    model: &crate::json::Json,
    selection: crate::edge_treatment_plan::EdgeSelection,
    treatment: EdgeTreatment,
) -> Result<TreatedColumn, &'static str> {
    let shell = crate::boundary_shell::boundary_shell(model)?;
    treat_model_selection_on_shell(model, &shell, selection, treatment, false)
}

fn request_tangent_chain(request: &crate::json::Json) -> Result<bool, &'static str> {
    match request.field("tangent_chain") {
        Ok(value) => value.bool(),
        Err("missing object field") => Ok(false),
        Err(error) => Err(error),
    }
}

fn treat_model_selection_on_shell(
    model: &crate::json::Json,
    shell: &crate::boundary_shell::BoundaryShell,
    selection: crate::edge_treatment_plan::EdgeSelection,
    treatment: EdgeTreatment,
    tangent_chain: bool,
) -> Result<TreatedColumn, &'static str> {
    let reason =
        match treat_column_selection(model, shell, selection.clone(), treatment, tangent_chain) {
            Err(reason @ (NON_CARTESIAN_RAIL | "backing side requires trace propagation")) => {
                reason
            }
            outcome => return outcome,
        };
    let plan = crate::edge_treatment_plan::resolve_edge_selection(shell, selection)?;
    crate::end_profile_sleeve::build(model, shell, &plan.edges, treatment)?.ok_or(reason)
}

const NON_CARTESIAN_RAIL: &str =
    "selected rail or its continuation requires a non-Cartesian treatment";

fn treat_column_selection(
    model: &crate::json::Json,
    shell: &crate::boundary_shell::BoundaryShell,
    selection: crate::edge_treatment_plan::EdgeSelection,
    treatment: EdgeTreatment,
    tangent_chain: bool,
) -> Result<TreatedColumn, &'static str> {
    use crate::edge_treatment_plan::EdgeSelection;
    use crate::edge_treatment_plan::{crease_plan, resolve_edge_selection};
    fn picked_edges(
        shell: &crate::boundary_shell::BoundaryShell,
        selection: &EdgeSelection,
    ) -> Result<Option<Vec<usize>>, &'static str> {
        let resolve_ref = |block: &str, side: &str, ordinal: usize| {
            let matches: Vec<_> = shell
                .faces
                .iter()
                .filter(|face| face.block == block && face.side == side)
                .collect();
            let [face] = matches.as_slice() else {
                return Err("selected block face does not exist or is ambiguous");
            };
            face.loop_edges
                .get(ordinal)
                .map(|edge| edge.0)
                .ok_or("selected face edge ordinal is out of range")
        };
        let mut result = BTreeSet::new();
        match selection {
            EdgeSelection::Edge {
                block,
                side,
                loop_edge,
            } => {
                result.insert(resolve_ref(block, side, *loop_edge)?);
            }
            EdgeSelection::EdgeChain { edges } => {
                for edge in edges {
                    result.insert(resolve_ref(&edge.block, &edge.side, edge.loop_edge)?);
                }
            }
            EdgeSelection::Group(items) => {
                for item in items {
                    let Some(edges) = picked_edges(shell, item)? else {
                        return Ok(None);
                    };
                    result.extend(edges);
                }
            }
            EdgeSelection::Face { .. } | EdgeSelection::Point { .. } => return Ok(None),
        }
        Ok(Some(result.into_iter().collect()))
    }
    let raw_picks = picked_edges(shell, &selection)?;
    let plan = resolve_edge_selection(shell, selection)?;
    let creases = crease_plan(shell)?;
    let source = crate::bracket_json::decode_blocks(model)?;
    if let Some(result) = selected_cap_sweep(
        model,
        shell,
        &plan.edges,
        raw_picks.as_deref(),
        &source,
        treatment,
        tangent_chain,
    ) {
        return result;
    }
    let mut nurbs = BTreeMap::new();
    let mut columns = BTreeMap::new();
    let mut covered_edges = BTreeSet::new();
    let mut treated_faces = BTreeSet::new();
    let items = match &plan.selection {
        EdgeSelection::Group(items) => items.as_slice(),
        item => std::slice::from_ref(item),
    };
    for item in items {
        let EdgeSelection::Face { feature } = item else {
            continue;
        };
        if !treated_faces.insert(feature.as_str()) {
            continue;
        }
        let faces: Vec<_> = shell
            .faces
            .iter()
            .filter(|f| &f.feature == feature)
            .collect();
        if !faces.is_empty() && faces.iter().all(|f| f.side == faces[0].side) {
            let (axis, upper) = crate::bracket_json::decode_side_name(&faces[0].side)?;
            let ids = faces.iter().map(|f| f.block.as_str()).collect();
            let cap = treat_rectangular_cap(&source, ids, axis, upper, treatment)?;
            covered_edges.extend(resolve_edge_selection(shell, item.clone())?.edges);
            for (id, spans) in cap.volumes.into_iter().filter(|(_, spans)| spans.len() > 1) {
                if columns.insert(id, spans).is_some() {
                    return Err(
                        "selected treatments overlap on a source volume and require a shared junction",
                    );
                }
            }
            nurbs.extend(cap.nurbs);
        }
    }
    let mut visited = BTreeSet::new();
    for e in plan
        .edges
        .into_iter()
        .filter(|e| creases.segments.contains(e) && !covered_edges.contains(e))
    {
        let rail = &shell.edges[e];
        let mut candidates = Vec::new();
        for face in shell
            .faces
            .iter()
            .filter(|f| f.loop_edges.iter().any(|v| v.0 == e))
        {
            let block = source
                .iter()
                .find(|b| b.id == face.block)
                .ok_or("unknown edge owner")?;
            let Ok(bounds) = affine_bounds(block) else {
                continue;
            };
            let mut fixed = [None; 3];
            for i in 0..3 {
                fixed[i] = [false, true].into_iter().find(|&s| {
                    rail.controls.iter().all(|h| {
                        i128::from(h[i]) == i128::from(bounds[i][usize::from(s)]) * i128::from(h[3])
                    })
                });
            }
            let axes: Vec<_> = (0..3).filter(|&i| fixed[i].is_none()).collect();
            if let [axis] = axes.as_slice() {
                candidates.push((block.id.clone(), fixed, *axis));
            }
        }
        candidates.sort();
        candidates.dedup();
        if !candidates.is_empty()
            && candidates
                .iter()
                .all(|(block, fixed, _)| visited.contains(&(block.clone(), *fixed)))
        {
            continue;
        }
        let mut edited = None;
        let mut last_error = "selected crease requires a curved rail constructor";
        for (block_id, fixed, axis) in candidates {
            if visited.contains(&(block_id.clone(), fixed)) {
                continue;
            }
            match treat_through_edge(
                &source,
                &block_id,
                CellEdge {
                    varying_axis: axis,
                    fixed_sides: fixed,
                },
                treatment,
            ) {
                Ok(result) => {
                    edited = Some((result, fixed));
                    break;
                }
                Err(error) => last_error = error,
            }
        }
        let (edited, fixed) = edited.ok_or(last_error)?;
        nurbs.extend(edited.nurbs);
        for (id, spans) in edited.volumes.into_iter().filter(|(_, s)| s.len() > 1) {
            visited.insert((id.clone(), fixed));
            if columns.insert(id, spans).is_some() {
                return Err("selected creases require a shared vertex junction");
            }
        }
    }
    if columns.is_empty() {
        return Err(
            "selection contains no physical crease; the selected spans share a tangent surface",
        );
    }
    let before = enumerate_faces(&source)?;
    let volumes: Vec<_> = source
        .into_iter()
        .map(|b| {
            let id = b.id.clone();
            let spans = columns.remove(&id).unwrap_or_else(|| vec![b]);
            (id, spans)
        })
        .collect();
    let flat: Vec<_> = volumes
        .iter()
        .flat_map(|(_, s)| s.iter().cloned())
        .collect();
    let after = enumerate_faces(&flat)?;
    let owners: std::collections::BTreeMap<_, _> = volumes
        .iter()
        .flat_map(|(id, spans)| spans.iter().map(move |s| (&s.id, id)))
        .collect();
    let ordered = |a: &String, b: &String| {
        if a < b {
            (a.clone(), b.clone())
        } else {
            (b.clone(), a.clone())
        }
    };
    let expected: BTreeSet<_> = before
        .interfaces
        .iter()
        .map(|f| ordered(&f.first.block, &f.second.block))
        .collect();
    let actual: BTreeSet<_> = after
        .interfaces
        .iter()
        .filter_map(|f| {
            let a = owners[&f.first.block];
            let b = owners[&f.second.block];
            (a != b).then(|| ordered(a, b))
        })
        .collect();
    if actual != expected {
        return Err("combined treatment changes parent adjacencies");
    }

    Ok(TreatedColumn {
        volumes,
        nurbs,
        origin_z_mm: 0,
    })
}

/// One tensor NURBS volume assembled from a treated parent's extracted pair.
/// Coordinates are homogeneous. The two spans occupy `\[0,1\]` and `\[1,2\]`.
#[derive(Debug)]
pub struct ColumnNurbs {
    pub degrees: [usize; 3],
    pub knots: [Vec<u8>; 3],
    pub controls: Vec<[i64; 4]>,
}

pub fn column_nurbs(spans: &[BracketBlock], axis: usize) -> Result<ColumnNurbs, &'static str> {
    if axis >= 3 {
        return Err("invalid join axis");
    }
    let [a, b] = spans else {
        return Err("expected two spans");
    };
    let deg = std::array::from_fn(|i| a.degrees[i].max(b.degrees[i]));
    if !(1..=2).contains(&deg[axis]) || (0..3).any(|i| i != axis && a.degrees[i] != b.degrees[i]) {
        return Err("unsupported column degrees");
    }
    let net = |block: &BracketBlock| -> Result<Vec<[i128; 4]>, &'static str> {
        if ![1, 2].contains(&block.degrees[axis])
            || block.controls.len() != block.degrees.iter().map(|v| v + 1).product::<usize>()
        {
            return Err("invalid column net");
        }
        let mut out = Vec::new();
        for i in 0..=deg[0] {
            for j in 0..=deg[1] {
                for k in 0..=deg[2] {
                    let q = [i, j, k];
                    let at = |t| {
                        let mut p = q;
                        p[axis] = t;
                        block.controls
                            [(p[0] * (1 + block.degrees[1]) + p[1]) * (1 + block.degrees[2]) + p[2]]
                    };
                    let t = q[axis];
                    let (l, r) = if block.degrees[axis] == deg[axis] {
                        (t, t)
                    } else {
                        (t / 2, t.div_ceil(2))
                    };
                    let (first, second) = (at(l), at(r));
                    let h = std::array::from_fn(|c| i128::from(first[c]) + i128::from(second[c]));
                    out.push(h);
                }
            }
        }
        let divisor = out.iter().flatten().copied().fold(0, gcd);
        if divisor == 0 {
            return Err("empty homogeneous column net");
        }
        for h in &mut out {
            for c in h {
                *c /= divisor;
            }
        }
        Ok(out)
    };
    let left = net(a)?;
    let right = net(b)?;
    let idx = |q: [usize; 3]| (q[0] * (deg[1] + 1) + q[1]) * (deg[2] + 1) + q[2];
    // A homogeneous net may have a different common scale on either side.
    // Match the gauges at the seam, then test every coefficient on that face.
    fn gcd(mut a: i128, mut b: i128) -> i128 {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a.abs()
    }
    let combine = |left: &[[i128; 4]], right: &[[i128; 4]]| -> Option<Vec<[i64; 4]>> {
        let mut seam = [0; 3];
        seam[axis] = deg[axis];
        let (lw, rw) = (left[idx(seam)][3], right[0][3]);
        if lw <= 0 || rw <= 0 {
            return None;
        }
        let common = gcd(lw, rw);
        let rescale = |h: [i128; 4], factor: i128| -> Option<[i128; 4]> {
            let [x, y, z, w] = h;
            Some([
                x.checked_mul(factor)?,
                y.checked_mul(factor)?,
                z.checked_mul(factor)?,
                w.checked_mul(factor)?,
            ])
        };
        let mut dim = deg;
        dim[axis] *= 2;
        let mut out = Vec::new();
        for i in 0..=dim[0] {
            for j in 0..=dim[1] {
                for k in 0..=dim[2] {
                    let mut q = [i, j, k];
                    let t = q[axis];
                    q[axis] = t.min(deg[axis]);
                    let l = rescale(left[idx(q)], rw / common)?;
                    q[axis] = t.saturating_sub(deg[axis]);
                    let r = rescale(right[idx(q)], lw / common)?;
                    if t == deg[axis] && l != r {
                        return None;
                    }
                    out.push(if t <= deg[axis] { l } else { r });
                }
            }
        }
        let divisor = out.iter().flatten().copied().fold(0, gcd);
        out.into_iter()
            .map(|h| {
                let [x, y, z, w] = h.map(|v| i64::try_from(v / divisor).ok());
                Some([x?, y?, z?, w?])
            })
            .collect()
    };
    let controls = combine(&left, &right)
        .or_else(|| combine(&right, &left))
        .ok_or("column join has different homogeneous traces")?;
    let knots = std::array::from_fn(|i| {
        let mut k = vec![0; deg[i] + 1];
        if i == axis {
            k.extend(vec![1; deg[i]])
        }
        k.extend(vec![if i == axis { 2 } else { 1 }; deg[i] + 1]);
        k
    });
    Ok(ColumnNurbs {
        degrees: deg,
        knots,
        controls,
    })
}

fn parse_treatment_selection(
    selection: &crate::json::Json,
) -> Result<crate::edge_treatment_plan::EdgeSelection, &'static str> {
    use crate::edge_treatment_plan::EdgeSelection;
    if selection.field("kind")?.text()? == "group" {
        let items = selection.field("items")?.items()?;
        let mut targets = Vec::with_capacity(items.len());
        for item in items {
            if item.field("kind")?.text()? == "group" {
                return Err("nested design groups are not supported");
            }
            targets.push(parse_treatment_selection(item)?);
        }
        return Ok(EdgeSelection::Group(targets));
    }
    Ok(match selection.field("kind")?.text()? {
        "edge" => EdgeSelection::Edge {
            block: selection.field("block")?.text()?.into(),
            side: selection.field("side")?.text()?.into(),
            loop_edge: selection.field("loop_edge")?.number()?,
        },
        "edges" => EdgeSelection::EdgeChain {
            edges: selection
                .field("edges")?
                .items()?
                .iter()
                .map(|edge| {
                    Ok(crate::edge_treatment_plan::EdgeReference {
                        block: edge.field("block")?.text()?.into(),
                        side: edge.field("side")?.text()?.into(),
                        loop_edge: edge.field("loop_edge")?.number()?,
                    })
                })
                .collect::<Result<_, &'static str>>()?,
        },
        "face" => EdgeSelection::Face {
            feature: selection.field("feature")?.text()?.into(),
        },
        "point" => {
            let [x, y, z, w] = selection.field("homogeneous")?.items()? else {
                return Err("expected four point coordinates");
            };
            EdgeSelection::Point {
                homogeneous: [x.number()?, y.number()?, z.number()?, w.number()?],
            }
        }
        _ => return Err("unknown selection kind"),
    })
}

/// Exchange a selected treatment for a complete set of tensor NURBS volumes.
pub fn build_selected_nurbs(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::edge_treatment::RationalLength;
    use crate::json::{object, Json};
    let geometry = audited_operand_geometry(model)?;
    let shell = verified_operand_shell(model, &geometry)?;
    let target = parse_treatment_selection(request.field("selection")?)?;
    let [n, d] = request.field("size_mm")?.items()? else {
        return Err("expected rational size");
    };
    let size = RationalLength {
        numerator: n.number()?,
        denominator: d.number()?,
    };
    let op = match request.field("operation")?.text()? {
        "fillet" => EdgeTreatment::Fillet { radius: size },
        "chamfer" => EdgeTreatment::Chamfer {
            setback_x: size,
            setback_y: size,
        },
        _ => return Err("unknown treatment"),
    };
    let mut edited = treat_model_selection_on_shell(
        &geometry,
        &shell,
        target,
        op,
        request_tangent_chain(request)?,
    )?;
    let origin = world_origin(&geometry, &edited)?;
    fn numbers<T: ToString>(v: impl IntoIterator<Item = T>) -> Json {
        Json::Array(v.into_iter().map(|n| Json::Number(n.to_string())).collect())
    }
    let mut volumes = Vec::new();
    for (id, spans) in edited.volumes {
        let patch = if let Some(p) = edited.nurbs.remove(&id) {
            p
        } else {
            let [b] = spans.as_slice() else {
                return Err("missing edited tensor map");
            };
            ColumnNurbs {
                degrees: b.degrees,
                knots: b.degrees.map(|p| [vec![0; p + 1], vec![1; p + 1]].concat()),
                controls: b.controls.clone(),
            }
        };
        volumes.push(object([
            ("id", Json::String(id)),
            ("degrees", numbers(patch.degrees)),
            (
                "knots",
                Json::Array(patch.knots.into_iter().map(numbers).collect()),
            ),
            (
                "controls",
                Json::Array(patch.controls.into_iter().map(numbers).collect()),
            ),
        ]));
    }
    Ok(with_frame(
        object([
            (
                "schema",
                Json::String(
                    if origin == 0 {
                        "selected_column_nurbs_v1"
                    } else {
                        "selected_column_nurbs_local_frame_v1"
                    }
                    .into(),
                ),
            ),
            ("volumes", Json::Array(volumes)),
            ("treatment", request.clone()),
        ]),
        origin,
    ))
}

/// Construct and export one selected edge treatment from an audited model.
/// The input model remains unchanged; the returned STEP represents the exact
/// edited Bezier spans and preserves the parent design-face provenance.
pub fn export_selected_treatment_step(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<String, &'static str> {
    use crate::edge_treatment::RationalLength;
    let geometry = audited_operand_geometry(model)?;
    let shell = verified_operand_shell(model, &geometry)?;
    let target = parse_treatment_selection(request.field("selection")?)?;
    let [n, d] = request.field("size_mm")?.items()? else {
        return Err("expected rational size");
    };
    let size = RationalLength {
        numerator: n.number()?,
        denominator: d.number()?,
    };
    let treatment = match request.field("operation")?.text()? {
        "fillet" => EdgeTreatment::Fillet { radius: size },
        "chamfer" => EdgeTreatment::Chamfer {
            setback_x: size,
            setback_y: size,
        },
        _ => return Err("unknown treatment"),
    };
    let treated = treat_model_selection_on_shell(
        &geometry,
        &shell,
        target,
        treatment,
        request_tangent_chain(request)?,
    )?;
    let origin = world_origin(&geometry, &treated)?;
    let mut replacements: BTreeMap<_, _> = treated.volumes.into_iter().collect();
    let mut cells = Vec::new();
    for block in crate::bracket_json::decode_blocks(&geometry)? {
        if let Some(spans) = replacements.remove(&block.id) {
            for (index, mut span) in spans.into_iter().enumerate() {
                span.id = format!("{}#span{index}", block.id);
                cells.push(span);
            }
        } else {
            let mut cell = block;
            cell.id = format!("{}#span0", cell.id);
            cells.push(cell);
        }
    }
    if !replacements.is_empty() {
        return Err("edited volume is absent from the source model");
    }
    crate::step_boundary::export_span_boundary_in_frame(cells, &geometry, true, origin)
}

/// Apply a selected treatment to a complete model, keeping the result as an
/// audited conforming Bezier complex suitable for the host STEP importer.
/// The edited source volumes are replaced by their exact span maps; the STEP
/// exporter stitches their shared faces into one closed material shell.
pub fn apply_selected_model(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    let next = apply_selected_model_payload(model, request)?;
    export_audited_operand_step(&next)?;
    Ok(next)
}

fn replay_legacy_operations(
    root: &crate::json::Json,
    operations: &[crate::json::Json],
) -> Result<crate::json::Json, &'static str> {
    use crate::json::{object, Json};
    if operand_history(root)?.is_some()
        || crate::interchange::audit(root)?.field("status")?.text()? != "valid"
    {
        return Err("native operand history root is not a canonical audited source model");
    }
    let source = crate::bracket_json::decode_blocks(root)?;
    let source_by_id: BTreeMap<_, _> = source.iter().map(|b| (b.id.as_str(), b)).collect();
    let root_origin = frame_origin_z_mm(root)?;
    let mut output_origin = root_origin;
    let mut replacements = BTreeMap::<String, (i64, Vec<BracketBlock>)>::new();

    for request in operations {
        let selection = parse_treatment_selection(request.field("selection")?)?;
        let [numerator, denominator] = request.field("size_mm")?.items()? else {
            return Err("expected rational size");
        };
        let size = crate::edge_treatment::RationalLength {
            numerator: numerator.number()?,
            denominator: denominator.number()?,
        };
        let treatment = match request.field("operation")?.text()? {
            "fillet" => EdgeTreatment::Fillet { radius: size },
            "chamfer" => EdgeTreatment::Chamfer {
                setback_x: size,
                setback_y: size,
            },
            _ => return Err("unknown treatment"),
        };
        // Qualify the operation using the original audited family path. Each
        // request must map to the root by exact source face/edge provenance.
        export_selected_treatment_step(root, request)?;
        let root_shell = crate::boundary_shell::boundary_shell(root)?;
        let edit = treat_model_selection_on_shell(
            root,
            &root_shell,
            selection,
            treatment,
            request_tangent_chain(request)?,
        )?;
        let edit_origin = world_origin(root, &edit)?;
        if edit_origin != root_origin {
            output_origin = edit_origin;
        }
        for (id, spans) in edit.volumes {
            let original = source_by_id
                .get(id.as_str())
                .ok_or("edit volume is absent from its audited root")?;
            if let [span] = spans.as_slice() {
                let unchanged = span.id == original.id
                    && span.degrees == original.degrees
                    && span.controls.len() == original.controls.len()
                    && span.controls.iter().zip(&original.controls).all(|(h, o)| {
                        h[0] == o[0]
                            && h[1] == o[1]
                            && h[3] == o[3]
                            && i128::from(h[2])
                                + (i128::from(edit_origin) - i128::from(root_origin))
                                    * i128::from(h[3])
                                == i128::from(o[2])
                    });
                if unchanged {
                    continue;
                }
            }
            if replacements.insert(id, (edit_origin, spans)).is_some() {
                return Err(
                    "native operations overlap on a source volume and need a shared junction",
                );
            }
        }
    }
    if replacements.is_empty() {
        return Err("native operand history contains no geometry edit");
    }
    let mut blocks = Vec::new();
    for block in source {
        let (from, mut spans) = replacements
            .remove(&block.id)
            .unwrap_or_else(|| (root_origin, vec![block]));
        if from != output_origin {
            let shift = i128::from(from) - i128::from(output_origin);
            for span in &mut spans {
                for h in &mut span.controls {
                    h[2] = i64::try_from(i128::from(h[2]) + shift * i128::from(h[3]))
                        .map_err(|_| "control net exceeds the common axial frame")?;
                }
            }
        }
        blocks.extend(spans);
    }
    if !replacements.is_empty() {
        return Err("edited volume is absent from the audited source model");
    }
    let mut encoded = Vec::with_capacity(blocks.len());
    fn numbers(values: impl IntoIterator<Item = i64>) -> Json {
        Json::Array(
            values
                .into_iter()
                .map(|value| Json::Number(value.to_string()))
                .collect(),
        )
    }
    for block in blocks {
        encoded.push(object([
            ("id", Json::String(block.id)),
            (
                "degrees",
                numbers(block.degrees.into_iter().map(|v| v as i64)),
            ),
            (
                "controls",
                Json::Array(block.controls.into_iter().map(numbers).collect()),
            ),
        ]));
    }
    let blocks_json = Json::Array(encoded);
    let decoded = crate::bracket_json::decode_blocks(&object([("blocks", blocks_json.clone())]))?;
    let incidence = enumerate_faces(&decoded)
        .map_err(|_| "independent native treatments do not form a conforming block complex")?;
    let model = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", blocks_json),
        ("topology", crate::bracket_json::topology(&incidence)),
        ("design_faces", treated_design_faces(&incidence, root)?),
    ]);
    let model = with_frame(model, output_origin);
    audit_treated_model(&model)?;
    Ok(model)
}

pub(crate) fn replay_independent_operations(
    root: &crate::json::Json,
    operations: &[crate::json::Json],
) -> Result<crate::json::Json, &'static str> {
    let first_current = operations.iter().position(|request| {
        request.field("selection_space").and_then(|v| v.text()).ok() == Some("current")
    });
    let Some(split) = first_current else {
        return replay_legacy_operations(root, operations);
    };
    let mut current = if split == 0 {
        root.clone()
    } else {
        replay_legacy_operations(root, &operations[..split])?
    };
    let mut before_cut = None;
    for (offset, request) in operations[split..].iter().enumerate() {
        if request.field("selection_space").and_then(|v| v.text()).ok() != Some("current") {
            return Err("native operation history cannot return to root selection space");
        }
        let is_cut = request.field("engine").and_then(|v| v.text()).ok()
            == Some("face_profile_extrusion_v1");
        let outer = request.field("engine").and_then(|v| v.text()).ok() == Some("treat_edges_v1")
            && request
                .field("selection")
                .and_then(|s| s.field("kind"))
                .and_then(|v| v.text())
                .ok()
                == Some("outer_cap_edges");
        let next = if outer && split + offset == 0 {
            // The through-cut following a closed cap edit operates on a
            // temporary span view of the authenticated persistent NURBS parent.
            let edge = crate::edge_ops::history::decode_treat_edges_v1(root, request)?;
            let crate::edge_ops::EdgeTreatmentOutcome::Accepted { model, .. } =
                crate::edge_ops::treat_edges(edge)
            else {
                return Err("persistent cap before through cut failed replay");
            };
            crate::face_profile_extrusion::persistent_cap_cut_view(&model)?
        } else if outer {
            let (stock, cut) = before_cut
                .take()
                .ok_or("outer perimeter requires a preceding native through cut")?;
            let edit = crate::edge_ops::history::decode_treat_edges_v1(&current, request)?;
            crate::edge_ops::request::perforated_perimeter::construct(&edit, &stock, cut)
                .map_err(|_| "outer perimeter after through cut failed replay")?
                .0
        } else {
            replay_operation_on_current(root, &current, request)?
        };
        before_cut = if is_cut {
            Some((current, request))
        } else {
            None
        };
        current = next;
    }
    Ok(current)
}

fn replay_operation_on_current(
    root: &crate::json::Json,
    current: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::json::{object, Json};
    if request.field("engine").and_then(|value| value.text()).ok() == Some("treat_edges_v1") {
        return crate::edge_ops::history::replay_treat_edges_v1(current, request);
    }
    if request.field("engine").and_then(|value| value.text()).ok()
        == Some("face_profile_extrusion_v1")
    {
        return crate::face_profile_extrusion::replay_cut(current, request);
    }
    let selection = parse_treatment_selection(request.field("selection")?)?;
    let [numerator, denominator] = request.field("size_mm")?.items()? else {
        return Err("expected rational size");
    };
    let size = crate::edge_treatment::RationalLength {
        numerator: numerator.number()?,
        denominator: denominator.number()?,
    };
    let treatment = match request.field("operation")?.text()? {
        "fillet" => EdgeTreatment::Fillet { radius: size },
        "chamfer" => EdgeTreatment::Chamfer {
            setback_x: size,
            setback_y: size,
        },
        _ => return Err("unknown treatment"),
    };
    let current_origin = frame_origin_z_mm(current)?;
    let source = crate::bracket_json::decode_blocks(current)?;
    let shell = verified_operand_shell(current, current)?;
    let edit = match edited_cap_on_parent(root, current, request)? {
        Some(edit) => edit,
        None => treat_model_selection_on_shell(
            current,
            &shell,
            selection,
            treatment,
            request_tangent_chain(request)?,
        )?,
    };
    let edit_origin = world_origin(current, &edit)?;
    let output_origin = edit_origin;
    let mut replacements: BTreeMap<String, Vec<BracketBlock>> = edit.volumes.into_iter().collect();
    let mut blocks = Vec::new();
    for block in source {
        if let Some(spans) = replacements.remove(&block.id) {
            blocks.extend(spans);
        } else {
            let mut unchanged = block;
            if current_origin != output_origin {
                let shift = i128::from(current_origin) - i128::from(output_origin);
                for h in &mut unchanged.controls {
                    h[2] = i64::try_from(i128::from(h[2]) + shift * i128::from(h[3]))
                        .map_err(|_| "control net exceeds the common axial frame")?;
                }
            }
            blocks.push(unchanged);
        }
    }
    if !replacements.is_empty() {
        return Err("edited volume is absent from the current model");
    }
    fn numbers(values: impl IntoIterator<Item = i64>) -> Json {
        Json::Array(
            values
                .into_iter()
                .map(|v| Json::Number(v.to_string()))
                .collect(),
        )
    }
    let blocks_json = Json::Array(
        blocks
            .into_iter()
            .map(|block| {
                object([
                    ("id", Json::String(block.id)),
                    (
                        "degrees",
                        numbers(block.degrees.into_iter().map(|v| v as i64)),
                    ),
                    (
                        "controls",
                        Json::Array(block.controls.into_iter().map(numbers).collect()),
                    ),
                ])
            })
            .collect(),
    );
    let decoded = crate::bracket_json::decode_blocks(&object([("blocks", blocks_json.clone())]))?;
    let incidence = enumerate_faces(&decoded)
        .map_err(|_| "sequential native treatments do not form a conforming block complex")?;
    let result = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", blocks_json),
        ("topology", crate::bracket_json::topology(&incidence)),
        ("design_faces", treated_design_faces(&incidence, current)?),
    ]);
    let result = with_frame(result, output_origin);
    audit_treated_model(&result)?;
    Ok(result)
}

fn apply_selected_model_payload(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    let geometry = audited_operand_geometry(model)?;
    let (root, mut operations) =
        operand_history(model)?.unwrap_or_else(|| (geometry.clone(), Vec::new()));
    let crate::json::Json::Object(mut request) = request.clone() else {
        return Err("treatment request must be an object");
    };
    request.insert(
        "selection_space".into(),
        crate::json::Json::String("current".into()),
    );
    operations.push(crate::json::Json::Object(request));
    let edited = replay_independent_operations(&root, &operations)?;
    with_operand_history(edited, root, operations)
}

pub(crate) fn operand_history(
    model: &crate::json::Json,
) -> Result<Option<(crate::json::Json, Vec<crate::json::Json>)>, &'static str> {
    use crate::json::Json;
    let Json::Object(fields) = model else {
        return Err("model must be an object");
    };
    let Some(history) = fields.get("solidcraft_operand") else {
        return Ok(None);
    };
    if history.field("schema")?.text()? != "audited_native_operand_v1" {
        return Err("unsupported native operand history schema");
    }
    let root = history.field("root_model")?.clone();
    let operations = history.field("operations")?.items()?.to_vec();
    if operations.is_empty() {
        return Err("native operand history must contain an operation");
    }
    Ok(Some((root, operations)))
}

/// Return the audited current geometry from a native feature payload. If the
/// payload has edit history, replay every operation from its root and require
/// exact JSON identity of the resulting geometry before accepting it.
pub fn audited_operand_geometry(
    model: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::json::Json;
    let Json::Object(fields) = model else {
        return Err("model must be an object");
    };
    let Some((root, operations)) = operand_history(model)? else {
        crate::interchange::audit(model)?;
        return Ok(model.clone());
    };
    if operand_history(&root)?.is_some()
        || crate::interchange::audit(&root)?.field("status")?.text()? != "valid"
    {
        return Err("native operand history root is not a canonical audited source model");
    }
    let current = replay_independent_operations(&root, &operations)?;
    let mut stored = fields.clone();
    stored.remove("solidcraft_operand");
    let stored = Json::Object(stored);
    if stored != current {
        return Err("native operand geometry does not match its replayed history");
    }
    audit_treated_model(&stored)?;
    Ok(stored)
}

pub(crate) fn with_operand_history(
    geometry: crate::json::Json,
    root: crate::json::Json,
    operations: Vec<crate::json::Json>,
) -> Result<crate::json::Json, &'static str> {
    use crate::json::{object, Json};
    let Json::Object(mut fields) = geometry else {
        return Err("native operand geometry must be an object");
    };
    fields.insert(
        "solidcraft_operand".into(),
        object([
            ("schema", Json::String("audited_native_operand_v1".into())),
            ("root_model", root),
            ("operations", Json::Array(operations)),
        ]),
    );
    Ok(Json::Object(fields))
}

/// Recreate the exact STEP representation associated with the last audited
/// native operation. This deliberately uses the same span-boundary exporter
/// as the edit, including its feature provenance and surface recognition.
pub fn export_audited_operand_step(model: &crate::json::Json) -> Result<String, &'static str> {
    let geometry = audited_operand_geometry(model)?;
    if operand_history(model)?.is_none() {
        return crate::step_boundary::export_step(&geometry);
    }
    let report = audit_treated_model(&geometry)?;
    let shell = crate::boundary_shell::shell_from_faces(
        &geometry,
        &report,
        "replayed_audited_treated_block_complex",
    )?;
    crate::step_boundary::write_shell_in_frame(shell, false, frame_origin_z_mm(&geometry)?)
}

/// Serialize the live host presentation while retaining the independent
/// partition STEP export for exchange and verification of earlier documents.
pub fn export_host_operand_step(model: &crate::json::Json) -> Result<String, &'static str> {
    let geometry = audited_operand_geometry(model)?;
    let shell = verified_operand_shell(model, &geometry)?;
    let owners = crate::host_face_owners::approved_face_owners(model, &shell)?;
    if owners.iter().all(Option::is_none) {
        return export_audited_operand_step(model);
    }
    crate::step_boundary::write_grouped_planes(shell, &owners, frame_origin_z_mm(&geometry)?)
}

/// Prepare an edit with the design-face presentation used by the desktop.
pub fn apply_selected_host_edit(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<(crate::json::Json, String), &'static str> {
    let next = apply_selected_model_payload(model, request)?;
    let step = export_host_operand_step(&next)?;
    Ok((next, step))
}

/// Prepare both outputs needed for one atomic native feature edit.
pub fn apply_selected_edit(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<(crate::json::Json, String), &'static str> {
    let next_model = apply_selected_model_payload(model, request)?;
    let step = export_audited_operand_step(&next_model)?;
    Ok((next_model, step))
}

/// Round or bevel the four creases bounding a coplanar rectangular cap.
/// Adjacent edge bands intersect along their common miter curve.
pub(crate) fn treat_rectangular_cap(
    source: &[BracketBlock],
    ids: BTreeSet<&str>,
    axis: usize,
    upper: bool,
    op: EdgeTreatment,
) -> Result<TreatedColumn, &'static str> {
    let size = match op {
        EdgeTreatment::Fillet { radius } => radius,
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } if setback_x == setback_y => setback_x,
        _ => return Err("cap requires equal setbacks"),
    };
    let r = i128::from(size.numerator);
    let d = i128::from(size.denominator);
    if r <= 0 || d <= 0 {
        return Err("invalid cap dimension");
    }
    let round = matches!(op, EdgeTreatment::Fillet { .. });
    let inc = enumerate_faces(source)?;
    let mut outer = [[i64::MAX, i64::MIN]; 3];
    let axes: Vec<_> = (0..3).filter(|&i| i != axis).collect();
    let mut section = None;
    let mut area = 0_i128;
    for b in source.iter().filter(|b| ids.contains(b.id.as_str())) {
        let bb = affine_bounds(b)?;
        if section.replace(bb[axis]).is_some_and(|v| v != bb[axis]) {
            return Err("cap column depth varies");
        }
        for i in 0..3 {
            outer[i][0] = outer[i][0].min(bb[i][0]);
            outer[i][1] = outer[i][1].max(bb[i][1]);
        }
        let width = |i: usize| i128::from(bb[i][1]) - i128::from(bb[i][0]);
        area = area
            .checked_add(
                width(axes[0])
                    .checked_mul(width(axes[1]))
                    .ok_or("cap area overflow")?,
            )
            .ok_or("cap area overflow")?;
    }
    let width = |i: usize| i128::from(outer[i][1]) - i128::from(outer[i][0]);
    if width(axes[0]).checked_mul(width(axes[1])) != Some(area) {
        return Err("cap footprint must be rectangular");
    }
    let mut volumes = Vec::new();
    let mut nurbs = std::collections::BTreeMap::new();
    let mut inside = 0;
    for f in &inc.interfaces {
        let l = ids.contains(f.first.block.as_str());
        let h = ids.contains(f.second.block.as_str());
        if l && h {
            inside += 1
        }
        if l != h {
            let side = if l { &f.first } else { &f.second };
            if side.axis != axis || side.upper == upper {
                return Err("cap band meets a lateral neighbor");
            }
        }
    }
    for b in source {
        if !ids.contains(b.id.as_str()) {
            volumes.push((b.id.clone(), vec![b.clone()]));
            continue;
        }
        let bounds = affine_bounds(b)?;
        let near = usize::from(upper);
        let far = 1 - near;
        let toward = if upper { 1 } else { -1 };
        if width(axis) * d <= r {
            return Err("cap treatment exceeds depth");
        }
        for &i in &axes {
            let count =
                i128::from(bounds[i][0] == outer[i][0]) + i128::from(bounds[i][1] == outer[i][1]);
            if (i128::from(bounds[i][1]) - i128::from(bounds[i][0])) * d <= count * r {
                return Err("cap treatment collapses a cell");
            }
        }
        let mut spans = Vec::new();
        for strip in [false, true] {
            let mut degrees = [1; 3];
            if strip && round {
                degrees[axis] = 2
            }
            let mut controls = Vec::new();
            for i in 0..=degrees[0] {
                for j in 0..=degrees[1] {
                    for k in 0..=degrees[2] {
                        let q = [i, j, k];
                        let t = if upper {
                            q[axis]
                        } else {
                            degrees[axis] - q[axis]
                        };
                        let w = if strip && round && t == 2 { 2 } else { 1 };
                        let mut h = [0; 4];
                        h[3] = i64::try_from(w * d).map_err(|_| "cap weight overflow")?;
                        for c in 0..3 {
                            let value = if c == axis {
                                if !strip && t == 0 {
                                    i128::from(bounds[c][far]) * d
                                } else {
                                    i128::from(bounds[c][near]) * d
                                        - if !strip || t == 0 { toward * r } else { 0 }
                                }
                            } else {
                                let side = q[c];
                                i128::from(bounds[c][side]) * d
                                    + if strip
                                        && t == degrees[axis]
                                        && bounds[c][side] == outer[c][side]
                                    {
                                        if side == 0 {
                                            r
                                        } else {
                                            -r
                                        }
                                    } else {
                                        0
                                    }
                            };
                            h[c] = i64::try_from(value.checked_mul(w).ok_or("cap overflow")?)
                                .map_err(|_| "cap control overflow")?;
                        }
                        controls.push(h);
                    }
                }
            }
            spans.push(BracketBlock {
                id: format!("{}:cap{}", b.id, usize::from(strip)),
                degrees,
                controls,
            });
        }
        nurbs.insert(b.id.clone(), column_nurbs(&spans, axis)?);
        volumes.push((b.id.clone(), spans));
    }
    let flat: Vec<_> = volumes
        .iter()
        .flat_map(|(_, s)| s.iter().cloned())
        .collect();
    if enumerate_faces(&flat)?.interfaces.len() != inc.interfaces.len() + ids.len() + inside {
        return Err("cap trace mismatch");
    }
    Ok(TreatedColumn {
        volumes,
        nurbs,
        origin_z_mm: 0,
    })
}
