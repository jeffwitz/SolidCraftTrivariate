//! Selected edge treatments on affine hexahedral cells in a conforming complex.
//!
//! The operation replaces one affine tensor cell by the exact local prism
//! construction. Its two untouched end faces are checked by the global face
//! incidence audit after replacement. This is a generic cell-level operation;
//! curved edge fans and multi-edge vertex junctions require separate templates.

use crate::{
    bracket::BracketBlock,
    edge_treatment::{EdgeTreatment, VolumeExpression, treat_orthogonal_prism_corner},
    incidence::{BlockSide, enumerate_faces},
    spatial_certificate::{CertificateStatus, certify_spatial},
};
use std::collections::{BTreeMap, BTreeSet};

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

fn affine_bounds(block: &BracketBlock) -> Result<[[i64; 2]; 3], &'static str> {
    if block.degrees != [1, 1, 1] || block.controls.len() != 8 {
        return Err("selected edge treatment currently requires an affine HEX8 cell");
    }
    let weight = block.controls[0][3];
    if weight <= 0 || block.controls.iter().any(|h| h[3] != weight) {
        return Err("selected edge treatment requires a common positive cell weight");
    }
    let mut bounds = [[i64::MAX, i64::MIN]; 3];
    for h in &block.controls {
        for axis in 0..3 {
            let coordinate = h[axis];
            if coordinate % weight != 0 {
                return Err("selected edge treatment requires integral affine cell bounds");
            }
            let value = coordinate / weight;
            bounds[axis][0] = bounds[axis][0].min(value);
            bounds[axis][1] = bounds[axis][1].max(value);
        }
    }
    if bounds.iter().any(|[lo, hi]| lo >= hi) {
        return Err("selected edge treatment requires a noncollapsed affine cell");
    }
    for (index, h) in block.controls.iter().enumerate() {
        for axis in 0..3 {
            if h[axis] / weight != bounds[axis][(index >> (2 - axis)) & 1] {
                return Err("cell is not a Cartesian tensor box");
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
    /// Edited parent IDs and their assembled, multi-span tensor maps.
    pub nurbs: std::collections::BTreeMap<String, ColumnNurbs>,
    pub volumes: Vec<(String, Vec<BracketBlock>)>,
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
    direction: &dyn Fn([i64; 4]) -> [i128; 2],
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
    let scale = d.checked_mul(r).ok_or("cap sweep scale overflow")?;
    let mut volumes = Vec::with_capacity(source.len());
    let mut nurbs = std::collections::BTreeMap::new();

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
        for i in 0..=px {
            for j in 0..=py {
                let a = at(i, j, 0);
                let b = at(i, j, 1);
                if a[0] != b[0]
                    || a[1] != b[1]
                    || a[3] != b[3]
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

        // Preserve the lower part of the original extrusion exactly. The
        // rational cut is represented by a common positive homogeneous scale.
        let mut base = Vec::with_capacity(block.controls.len());
        for i in 0..=px {
            for j in 0..=py {
                let a = at(i, j, 0);
                let w = i128::from(a[3]);
                let z_ends = if upper_cap {
                    [i128::from(base_z) * d, cut]
                } else {
                    [cut, i128::from(top_z) * d]
                };
                for z_num in z_ends {
                    base.push([
                        i64::try_from(i128::from(a[0]) * scale)
                            .map_err(|_| "cap sweep control exceeds i64")?,
                        i64::try_from(i128::from(a[1]) * scale)
                            .map_err(|_| "cap sweep control exceeds i64")?,
                        i64::try_from(z_num * w * r)
                            .map_err(|_| "cap sweep control exceeds i64")?,
                        i64::try_from(w * scale).map_err(|_| "cap sweep control exceeds i64")?,
                    ]);
                }
            }
        }
        let base_block = BracketBlock {
            id: format!("{}#{}", block.id, if upper_cap { 0 } else { 1 }),
            degrees: block.degrees,
            controls: base,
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
                let input = at(i, j, 0);
                let disp = direction([input[0], input[1], cap_z * input[3], input[3]]);
                for (k, &weight_factor) in profile_weights.iter().enumerate() {
                    let mut h = [0_i128; 4];
                    h[3] = i128::from(input[3]) * scale * weight_factor;
                    h[0] = i128::from(input[0]) * scale * weight_factor;
                    h[1] = i128::from(input[1]) * scale * weight_factor;
                    let shifted_endpoint = if upper_cap { k == top_degree } else { k == 0 };
                    if shifted_endpoint {
                        let profile_numerator = if round { 2 * n } else { n };
                        h[0] = h[0]
                            .checked_add(disp[0] * profile_numerator)
                            .ok_or("cap sweep coordinate overflow")?;
                        h[1] = h[1]
                            .checked_add(disp[1] * profile_numerator)
                            .ok_or("cap sweep coordinate overflow")?;
                    }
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
                    h[2] = i128::from(input[3]) * r * z_numerator;
                    let q =
                        h.map(|v| i64::try_from(v).map_err(|_| "cap sweep control exceeds i64"));
                    top.push([q[0]?, q[1]?, q[2]?, q[3]?]);
                }
            }
        }
        let mut degrees = block.degrees;
        degrees[2] = top_degree;
        let top_block = BracketBlock {
            id: format!("{}#{}", block.id, if upper_cap { 1 } else { 0 }),
            degrees,
            controls: top,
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
                return Err("cap sweep Jacobian factor has no positive Bernstein certificate");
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
    Ok(TreatedColumn { volumes, nurbs })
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
    Ok(TreatedColumn { volumes, nurbs })
}

fn selected_cap_sweep(
    model: &crate::json::Json,
    shell: &crate::boundary_shell::BoundaryShell,
    edges: &[usize],
    source: &[BracketBlock],
    treatment: EdgeTreatment,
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
    for &index in edges {
        let edge = shell.edges.get(index)?;
        let on_plane = |axis: usize| {
            edge.controls
                .iter()
                .all(|h| h[3] > 0 && h[axis] == 0 && i128::from(h[2]) == 40 * i128::from(h[3]))
        };
        if on_plane(0) {
            x_rail = true;
            selected_x.insert(index);
        } else if on_plane(1) {
            y_rail = true;
            selected_y.insert(index);
        } else {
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
    if (x_rail && selected_x != full_x) || (y_rail && selected_y != full_y) {
        return None;
    }
    let circular = if return_edges.is_empty() {
        None
    } else {
        CircularReturn::identify(model, shell, &return_edges)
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
    let radius = circular.as_ref().map_or(1_i64, |c| c.radius);
    let direction = |h: [i64; 4]| {
        let mut v = [0_i128; 2];
        let w = i128::from(h[3]);
        if x_rail && h[0] == 0 {
            v[0] += i128::from(radius) * w;
        }
        if y_rail && h[1] == 0 {
            v[1] += i128::from(radius) * w;
        }
        if let Some(c) = &circular {
            let q = c.direction(h);
            v[0] += q[0];
            v[1] += q[1];
        }
        v
    };
    Some(sweep_extruded_cap(
        source, cap_z, upper, size, radius, round, &direction,
    ))
}

/// Resolve a design face, edge or vertex on an audited model and edit all
/// incident physical crease chains atomically. Disjoint columns may be edited
/// together. Intersecting treatment bands require a vertex junction.
pub fn treat_model_selection(
    model: &crate::json::Json,
    selection: crate::edge_treatment_plan::EdgeSelection,
    treatment: EdgeTreatment,
) -> Result<TreatedColumn, &'static str> {
    use crate::edge_treatment_plan::{crease_plan, resolve_edge_selection};
    let shell = crate::boundary_shell::boundary_shell(model)?;
    use crate::edge_treatment_plan::EdgeSelection;
    let plan = resolve_edge_selection(&shell, selection)?;
    let creases = crease_plan(&shell)?;
    let source = crate::bracket_json::decode_blocks(model)?;
    if let Some(result) = selected_cap_sweep(model, &shell, &plan.edges, &source, treatment) {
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
            covered_edges.extend(resolve_edge_selection(&shell, item.clone())?.edges);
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

    Ok(TreatedColumn { volumes, nurbs })
}

/// One tensor NURBS volume assembled from a treated parent's extracted pair.
/// Coordinates are homogeneous. The two spans occupy [0,1] and [1,2].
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
    use crate::json::{Json, object};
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
    let mut edited = treat_model_selection(model, target, op)?;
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
    Ok(object([
        ("schema", Json::String("selected_column_nurbs_v1".into())),
        ("volumes", Json::Array(volumes)),
        ("treatment", request.clone()),
    ]))
}

/// Construct and export one selected edge treatment from an audited model.
/// The input model remains unchanged; the returned STEP represents the exact
/// edited Bezier spans and preserves the parent design-face provenance.
pub fn export_selected_treatment_step(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<String, &'static str> {
    use crate::edge_treatment::RationalLength;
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
    let treated = treat_model_selection(model, target, treatment)?;
    let mut replacements: BTreeMap<_, _> = treated.volumes.into_iter().collect();
    let mut cells = Vec::new();
    for block in crate::bracket_json::decode_blocks(model)? {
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
    crate::step_boundary::export_span_boundary(cells, model, true)
}

/// Apply a selected treatment to a complete model, keeping the result as an
/// audited conforming Bezier complex suitable for the host STEP importer.
/// The edited source volumes are replaced by their exact span maps; the STEP
/// exporter stitches their shared faces into one closed material shell.
pub fn apply_selected_model(
    model: &crate::json::Json,
    request: &crate::json::Json,
) -> Result<crate::json::Json, &'static str> {
    use crate::edge_treatment::RationalLength;
    use crate::json::Json;
    use std::collections::BTreeMap;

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

    let treated = treat_model_selection(model, target, op)?;
    let mut replacements: BTreeMap<String, Vec<BracketBlock>> =
        treated.volumes.into_iter().collect();
    let source = crate::bracket_json::decode_blocks(model)?;
    let mut blocks = Vec::new();
    for block in source {
        if let Some(spans) = replacements.remove(&block.id) {
            blocks.extend(spans);
        } else {
            blocks.push(block);
        }
    }
    if !replacements.is_empty() {
        return Err("edited volume is absent from the source model");
    }
    fn numbers(xs: impl IntoIterator<Item = i64>) -> Json {
        Json::Array(
            xs.into_iter()
                .map(|x| Json::Number(x.to_string()))
                .collect(),
        )
    }
    let encoded_blocks = Json::Array(
        blocks
            .into_iter()
            .map(|b| {
                let mut fields = BTreeMap::new();
                fields.insert("id".into(), Json::String(b.id));
                fields.insert(
                    "degrees".into(),
                    numbers(b.degrees.into_iter().map(|x| x as i64)),
                );
                fields.insert(
                    "controls".into(),
                    Json::Array(b.controls.into_iter().map(numbers).collect()),
                );
                Json::Object(fields)
            })
            .collect(),
    );
    let Json::Object(mut fields) = model.clone() else {
        return Err("model must be an object");
    };
    fields.insert("blocks".into(), encoded_blocks);
    let result = Json::Object(fields);
    crate::interchange::audit(&result)?;
    Ok(result)
}

/// Round or bevel the four creases bounding a coplanar rectangular cap.
/// Adjacent edge bands intersect along their common miter curve.
fn treat_rectangular_cap(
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
                                        if side == 0 { r } else { -r }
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
    Ok(TreatedColumn { volumes, nurbs })
}
