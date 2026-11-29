//! Exact treatment of a selected planar end contour on an extruded block complex.
//!
//! The contour is resolved from boundary identity and its homogeneous curve
//! traces. A common parameter/coordinate permutation lets us reuse the native
//! cap-sweep construction for any extrusion axis.

use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    bracket::BracketBlock,
    edge_treatment::EdgeTreatment,
    edge_treatment_complex::TreatedColumn,
    json::Json,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone)]
struct DirectedEdge {
    index: usize,
    from: usize,
    to: usize,
    forward: bool,
}

#[derive(Clone, Copy)]
struct CapSide {
    parameter_axis: usize,
    upper: bool,
}

fn same_plane(controls: &[[i64; 4]], axis: usize, value: i64) -> bool {
    controls
        .iter()
        .all(|h| h[3] > 0 && i128::from(h[axis]) == i128::from(value) * i128::from(h[3]))
}

fn face_in_plane(face: &ShellFace, axis: usize, value: i64) -> bool {
    same_plane(&face.controls, axis, value)
}

fn face_outward_normal_sign(face: &ShellFace, normal_axis: usize) -> Result<i128, &'static str> {
    let [p, q] = face.degrees;
    if p == 0 || q == 0 || face.controls.len() != (p + 1) * (q + 1) {
        return Err("selected cap face has no oriented two-dimensional chart");
    }
    let at = |i: usize, j: usize| face.controls[i * (q + 1) + j];
    let a = at(0, 0);
    let u = at(1, 0);
    let v = at(0, 1);
    let delta = |b: [i64; 4]| -> [i128; 3] {
        std::array::from_fn(|axis| {
            i128::from(b[axis]) * i128::from(a[3]) - i128::from(a[axis]) * i128::from(b[3])
        })
    };
    let du = delta(u);
    let dv = delta(v);
    let cross = match normal_axis {
        0 => du[1] * dv[2] - du[2] * dv[1],
        1 => du[2] * dv[0] - du[0] * dv[2],
        _ => du[0] * dv[1] - du[1] * dv[0],
    };
    if cross == 0 {
        return Err("selected cap face has indeterminate orientation");
    }
    Ok(cross.signum() * if face.same_sense { 1 } else { -1 })
}

fn plane_axes(normal: usize, outward_sign: i128) -> [usize; 2] {
    let (mut axes, orientation) = match normal {
        0 => ([1, 2], 1_i128),
        1 => ([0, 2], -1_i128),
        _ => ([0, 1], 1_i128),
    };
    if orientation != outward_sign {
        axes.swap(0, 1);
    }
    axes
}

fn select_contour(
    shell: &BoundaryShell,
    edges: &[usize],
) -> Result<Option<(usize, i64, [usize; 2], Vec<DirectedEdge>, Vec<String>)>, &'static str> {
    if edges.len() < 3 {
        return Ok(None);
    }
    let selected: BTreeSet<_> = edges.iter().copied().collect();
    if selected.len() != edges.len() {
        return Err("selected end contour repeats an edge");
    }
    if selected.iter().any(|&index| index >= shell.edges.len()) {
        return Err("selected end contour contains an unknown edge");
    }
    let mut plane = None;
    for axis in 0..3 {
        let Some(first) = selected.iter().next().and_then(|&i| shell.edges.get(i)) else {
            continue;
        };
        let Some(&coord) = first.controls.first().map(|h| h[axis]).as_ref() else {
            continue;
        };
        if first
            .controls
            .first()
            .is_none_or(|h| h[3] <= 0 || coord % h[3] != 0)
        {
            continue;
        }
        let value = i64::try_from(coord / first.controls[0][3]).ok();
        let Some(value) = value else { continue };
        if selected.iter().all(|&i| {
            shell.edges[i]
                .controls
                .iter()
                .all(|h| h[3] > 0 && i128::from(h[axis]) == i128::from(value) * i128::from(h[3]))
        }) {
            plane = Some((axis, value));
            break;
        }
    }
    let Some((normal_axis, plane_value)) = plane else {
        return Ok(None);
    };
    let cap_faces: Vec<_> = shell
        .faces
        .iter()
        .filter(|face| {
            face_in_plane(face, normal_axis, plane_value)
                && face
                    .loop_edges
                    .iter()
                    .any(|(edge, _)| selected.contains(edge))
        })
        .collect();
    if cap_faces.is_empty() {
        return Ok(None);
    }
    let mut directed = BTreeMap::<usize, (usize, usize)>::new();
    let mut owners = BTreeSet::new();
    for face in &cap_faces {
        owners.insert(face.block.clone());
        for &(index, forward) in &face.loop_edges {
            if !selected.contains(&index) {
                continue;
            }
            let edge = &shell.edges[index];
            let pair = if forward {
                (edge.vertices[0], edge.vertices[1])
            } else {
                (edge.vertices[1], edge.vertices[0])
            };
            if directed.insert(index, pair).is_some_and(|old| old != pair) {
                return Err("selected contour has inconsistent cap-face winding");
            }
        }
    }
    if directed.len() != selected.len() {
        return Err("selected edges do not form one cap boundary contour");
    }
    let mut outgoing = BTreeMap::<usize, usize>::new();
    let mut incoming = BTreeSet::new();
    for (&edge, &(from, to)) in &directed {
        if outgoing.insert(from, edge).is_some() || !incoming.insert(to) {
            return Err("selected end contour is branched or open");
        }
    }
    if outgoing.len() != selected.len() || incoming != outgoing.keys().copied().collect() {
        return Err("selected end contour is not a closed simple chain");
    }
    let start = *outgoing.keys().next().ok_or("empty end contour")?;
    let mut chain = Vec::with_capacity(selected.len());
    let mut current = start;
    let mut visited = BTreeSet::new();
    loop {
        let edge_index = *outgoing
            .get(&current)
            .ok_or("selected end contour is open")?;
        if !visited.insert(edge_index) {
            break;
        }
        let (from, to) = directed[&edge_index];
        chain.push(DirectedEdge {
            index: edge_index,
            from,
            to,
            forward: shell.edges[edge_index].vertices == [from, to],
        });
        current = to;
    }
    if current != start || visited != selected {
        return Err("selection must resolve to exactly one closed end contour");
    }
    let outward_sign = face_outward_normal_sign(cap_faces[0], normal_axis)?;
    if cap_faces
        .iter()
        .any(|face| face_outward_normal_sign(face, normal_axis).ok() != Some(outward_sign))
    {
        return Err("selected cap patches have inconsistent outward orientation");
    }
    let axes = plane_axes(normal_axis, outward_sign);
    let mut area = crate::constraint_system::Ratio::zero();
    for item in &chain {
        let a = &shell.vertices[item.from];
        let b = &shell.vertices[item.to];
        if a[3] <= 0 || b[3] <= 0 {
            return Err("selected contour has invalid homogeneous vertices");
        }
        let numerator = a[axes[0]]
            .checked_mul(b[axes[1]])
            .and_then(|x| {
                a[axes[1]]
                    .checked_mul(b[axes[0]])
                    .and_then(|y| x.checked_sub(y))
            })
            .ok_or("end contour orientation overflow")?;
        let denominator = a[3]
            .checked_mul(b[3])
            .ok_or("end contour orientation overflow")?;
        area = area.checked_add(crate::constraint_system::Ratio::new(
            numerator,
            denominator,
        )?)?;
    }
    if area.numerator() <= 0 {
        return Err("selected contour bounds a void or has reversed shell winding");
    }
    Ok(Some((
        normal_axis,
        plane_value,
        axes,
        chain,
        owners.into_iter().collect(),
    )))
}

fn cap_side(
    block: &BracketBlock,
    normal_axis: usize,
    plane: i64,
) -> Result<Option<CapSide>, &'static str> {
    let mut result = None;
    for axis in 0..3 {
        for upper in [false, true] {
            let mut on_plane = true;
            for i in 0..=block.degrees[0] {
                for j in 0..=block.degrees[1] {
                    for k in 0..=block.degrees[2] {
                        let q = [i, j, k];
                        if q[axis] != if upper { block.degrees[axis] } else { 0 } {
                            continue;
                        }
                        let h = block.controls
                            [(i * (block.degrees[1] + 1) + j) * (block.degrees[2] + 1) + k];
                        if h[3] <= 0 {
                            return Err("cap block has a nonpositive weight");
                        }
                        if i128::from(h[normal_axis]) != i128::from(plane) * i128::from(h[3]) {
                            on_plane = false;
                        }
                    }
                }
            }
            if !on_plane {
                continue;
            }
            let other = !upper;
            let mut other_coord = None;
            for i in 0..=block.degrees[0] {
                for j in 0..=block.degrees[1] {
                    for k in 0..=block.degrees[2] {
                        let q = [i, j, k];
                        if q[axis] != if other { block.degrees[axis] } else { 0 } {
                            continue;
                        }
                        let h = block.controls
                            [(i * (block.degrees[1] + 1) + j) * (block.degrees[2] + 1) + k];
                        let coord = i128::from(h[normal_axis]);
                        if coord % i128::from(h[3]) != 0 {
                            return Err("cap extrusion plane is nonintegral");
                        }
                        let v = i64::try_from(coord / i128::from(h[3]))
                            .map_err(|_| "cap extrusion coordinate exceeds i64")?;
                        if other_coord.replace(v).is_some_and(|previous| previous != v) {
                            return Err("cap block is not an axial extrusion");
                        }
                    }
                }
            }
            let far = other_coord.ok_or("cap block has no opposite end")?;
            if far == plane {
                continue;
            }
            if result
                .replace(CapSide {
                    parameter_axis: axis,
                    upper,
                })
                .is_some()
            {
                return Err("cap extrusion side is ambiguous");
            }
        }
    }
    Ok(result)
}

fn permute_block(block: &BracketBlock, params: [usize; 3], physical: [usize; 3]) -> BracketBlock {
    let degrees = params.map(|axis| block.degrees[axis]);
    let mut controls = Vec::with_capacity(degrees.iter().map(|p| p + 1).product());
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            for k in 0..=degrees[2] {
                let q = [i, j, k];
                let mut old = [0; 3];
                for a in 0..3 {
                    old[params[a]] = q[a];
                }
                let h = block.controls
                    [(old[0] * (block.degrees[1] + 1) + old[1]) * (block.degrees[2] + 1) + old[2]];
                controls.push([h[physical[0]], h[physical[1]], h[physical[2]], h[3]]);
            }
        }
    }
    BracketBlock {
        id: block.id.clone(),
        degrees,
        controls,
    }
}

fn unpermute_block(block: &BracketBlock, params: [usize; 3], physical: [usize; 3]) -> BracketBlock {
    let mut degrees = [0; 3];
    for a in 0..3 {
        degrees[params[a]] = block.degrees[a];
    }
    let mut controls = vec![[0; 4]; degrees.iter().map(|p| p + 1).product()];
    for i in 0..=block.degrees[0] {
        for j in 0..=block.degrees[1] {
            for k in 0..=block.degrees[2] {
                let q = [i, j, k];
                let mut old = [0; 3];
                for a in 0..3 {
                    old[params[a]] = q[a];
                }
                let mut h = [0; 4];
                for a in 0..3 {
                    h[physical[a]] = block.controls
                        [(i * (block.degrees[1] + 1) + j) * (block.degrees[2] + 1) + k][a];
                }
                h[3] = block.controls
                    [(i * (block.degrees[1] + 1) + j) * (block.degrees[2] + 1) + k][3];
                controls[(old[0] * (degrees[1] + 1) + old[1]) * (degrees[2] + 1) + old[2]] = h;
            }
        }
    }
    BracketBlock {
        id: block.id.clone(),
        degrees,
        controls,
    }
}

fn permutation_parity(p: [usize; 3]) -> bool {
    let mut inversions = 0;
    for i in 0..3 {
        for j in i + 1..3 {
            inversions += usize::from(p[i] > p[j]);
        }
    }
    inversions % 2 == 1
}

fn face_edge_slots(
    face: &ShellFace,
    loop_index: usize,
) -> Result<Vec<(usize, usize)>, &'static str> {
    let [p, q] = face.degrees;
    let raw_index = if face.same_sense {
        loop_index
    } else {
        3usize
            .checked_sub(loop_index)
            .ok_or("invalid cap loop index")?
    };
    let mut slots = match raw_index {
        0 => (0..=p).map(|i| (i, 0)).collect::<Vec<_>>(),
        1 => (0..=q).map(|j| (p, j)).collect(),
        2 => (0..=p).rev().map(|i| (i, q)).collect(),
        3 => (0..=q).rev().map(|j| (0, j)).collect(),
        _ => return Err("invalid cap loop index"),
    };
    if !face.same_sense {
        slots.reverse();
    }
    Ok(slots)
}

fn face_parameter_axes(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn equal_homogeneous_point(a: [i64; 3], b: [i64; 3]) -> bool {
    a[2] > 0
        && b[2] > 0
        && i128::from(a[0]) * i128::from(b[2]) == i128::from(b[0]) * i128::from(a[2])
        && i128::from(a[1]) * i128::from(b[2]) == i128::from(b[1]) * i128::from(a[2])
}

/// Build an atomic sleeve edit for one complete, convex, planar exterior contour.
pub fn build(
    current: &Json,
    shell: &BoundaryShell,
    edges: &[usize],
    treatment: EdgeTreatment,
) -> Result<Option<TreatedColumn>, &'static str> {
    let Some((normal_axis, plane, axes, chain, seed_ids)) = select_contour(shell, edges)? else {
        return Ok(None);
    };
    let (profile_distance, axial_size, round) = match treatment {
        EdgeTreatment::Fillet { radius } => (radius, radius, true),
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => (setback_x, setback_y, false),
    };
    if profile_distance.numerator <= 0
        || profile_distance.denominator <= 0
        || axial_size.numerator <= 0
        || axial_size.denominator <= 0
    {
        return Err("end sleeve setbacks must be positive rationals");
    }
    let blocks = crate::bracket_json::decode_blocks(current)?;
    let incidence = crate::incidence::enumerate_faces(&blocks)?;
    let mut sides = BTreeMap::new();
    let mut candidates = BTreeSet::new();
    for block in &blocks {
        if let Some(side) = cap_side(block, normal_axis, plane)? {
            sides.insert(block.id.clone(), side);
            candidates.insert(block.id.clone());
        }
    }
    if seed_ids.iter().any(|id| !candidates.contains(id)) {
        return Err("selected cap face is not an axial end of its source blocks");
    }
    let mut cap_ids: BTreeSet<_> = seed_ids.into_iter().collect();
    let mut pending: Vec<_> = cap_ids.iter().cloned().collect();
    while let Some(id) = pending.pop() {
        for interface in &incidence.interfaces {
            let neighbor = if interface.first.block == id {
                Some(&interface.second.block)
            } else if interface.second.block == id {
                Some(&interface.first.block)
            } else {
                None
            };
            if let Some(neighbor) = neighbor {
                if candidates.contains(neighbor) && cap_ids.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    let seed_side = sides[cap_ids.iter().next().ok_or("empty cap sleeve")?];
    let param_axis = seed_side.parameter_axis;
    let upper = seed_side.upper;
    for id in &cap_ids {
        let side = sides[id];
        if side.parameter_axis != param_axis || side.upper != upper {
            return Err("cap end cells use incompatible extrusion parameter directions");
        }
    }
    let mut profile_segments = Vec::with_capacity(chain.len());
    for edge in &chain {
        let mut controls: Vec<[i64; 3]> = shell.edges[edge.index]
            .controls
            .iter()
            .map(|h| [h[axes[0]], h[axes[1]], h[3]])
            .collect();
        if !edge.forward {
            controls.reverse();
        }
        profile_segments.push(crate::end_profile_offset::ProfileSegment { controls });
    }
    let profile =
        crate::end_profile_offset::offset_closed_profile(&profile_segments, profile_distance)?;
    let allowed = crate::constraint_system::Ratio::new(1, 1_000)?;
    if profile.bound.numerator < 0
        || crate::constraint_system::Ratio::new(
            i128::from(profile.bound.numerator),
            i128::from(profile.bound.denominator),
        )?
        .cmp_value(&allowed)
        .is_gt()
    {
        return Err("end sleeve offset exceeds the approved 0.001 mm bound");
    }
    if profile.segments.len() != chain.len() {
        return Err("profile offset did not preserve selected edge segmentation");
    }
    let mut target_scale = 1_i128;
    for point in profile.segments.iter().flatten() {
        if point[2] <= 0 {
            return Err("offset profile contains a nonpositive weight");
        }
        let w = i128::from(point[2]);
        let mut a = target_scale;
        let mut b = w;
        while b != 0 {
            (a, b) = (b, a % b);
        }
        target_scale = target_scale
            .checked_div(a)
            .and_then(|v| v.checked_mul(w))
            .ok_or("offset control gauge overflow")?;
    }
    let other_params: Vec<_> = (0..3).filter(|&a| a != param_axis).collect();
    let mut params = [other_params[0], other_params[1], param_axis];
    let physical = [axes[0], axes[1], normal_axis];
    if permutation_parity(params) != permutation_parity(physical) {
        params.swap(0, 1);
    }
    let chain_positions: BTreeMap<_, _> = chain
        .iter()
        .enumerate()
        .map(|(position, edge)| (edge.index, position))
        .collect();
    let mut indexed_targets = BTreeMap::<(String, [usize; 3]), [i64; 3]>::new();
    for face in shell
        .faces
        .iter()
        .filter(|face| cap_ids.contains(&face.block) && face_in_plane(face, normal_axis, plane))
    {
        let (face_axis, face_upper) = crate::bracket_json::decode_side_name(&face.side)?;
        if face_axis != param_axis || face_upper != sides[&face.block].upper {
            return Err("cap boundary face does not match its extrusion side");
        }
        for (loop_index, &(edge_index, face_forward)) in face.loop_edges.iter().enumerate() {
            let Some(&profile_index) = chain_positions.get(&edge_index) else {
                continue;
            };
            let edge = &chain[profile_index];
            let slots = face_edge_slots(face, loop_index)?;
            let target = &profile.segments[profile_index];
            if slots.len() != target.len() {
                return Err("offset changed the selected cap edge control count");
            }
            let face_matches_profile = face_forward == edge.forward;
            let block = blocks
                .iter()
                .find(|block| block.id == face.block)
                .ok_or("missing cap face owner")?;
            let face_axes = face_parameter_axes(face_axis);
            for control in 0..slots.len() {
                let target_control = if face_matches_profile {
                    control
                } else {
                    slots.len() - 1 - control
                };
                let (u, v) = slots[control];
                let mut old_index = [0; 3];
                old_index[face_axis] = usize::from(face_upper) * block.degrees[face_axis];
                old_index[face_axes[0]] = u;
                old_index[face_axes[1]] = v;
                let mut new_index = [0; 3];
                for axis in 0..3 {
                    new_index[axis] = old_index[params[axis]];
                }
                let new_point = target[target_control];
                let key = (face.block.clone(), new_index);
                if let Some(previous) = indexed_targets.insert(key, new_point) {
                    if !equal_homogeneous_point(previous, new_point) {
                        return Err("selected contour gives conflicting control displacements");
                    }
                }
            }
        }
    }
    if indexed_targets.is_empty() {
        return Err("selected contour has no cap control rows");
    }
    let transformed: Vec<_> = blocks
        .iter()
        .filter(|b| cap_ids.contains(&b.id))
        .map(|b| permute_block(b, params, physical))
        .collect();
    let mut n = i128::from(axial_size.numerator);
    let mut d = i128::from(axial_size.denominator);
    let mut a = n;
    let mut b = d;
    while b != 0 {
        (a, b) = (b, a % b);
    }
    n /= a;
    d /= a;
    let direction_scale = target_scale
        .checked_mul(n)
        .ok_or("sleeve direction scale overflow")?;
    let direction_denominator =
        i64::try_from(direction_scale).map_err(|_| "sleeve direction denominator exceeds i64")?;
    let overflow = std::cell::Cell::new(false);
    let direction = |block: &BracketBlock, index: [usize; 3], h: [i64; 4]| -> [i128; 2] {
        if let Some(target) = indexed_targets.get(&(block.id.clone(), index)) {
            let gauge = target_scale / i128::from(target[2]);
            let delta = |axis: usize| {
                i128::from(target[axis])
                    .checked_mul(i128::from(h[3]))
                    .and_then(|v| {
                        i128::from(h[axis])
                            .checked_mul(i128::from(target[2]))
                            .and_then(|w| v.checked_sub(w))
                    })
                    .and_then(|v| v.checked_mul(gauge))
                    .and_then(|v| v.checked_mul(d))
            };
            match (delta(0), delta(1)) {
                (Some(dx), Some(dy)) => [dx, dy],
                _ => {
                    overflow.set(true);
                    [0, 0]
                }
            }
        } else {
            [0, 0]
        }
    };
    let collapsed_boundary_rail = profile.segments.iter().any(|segment| {
        segment.first().is_some_and(|first| {
            segment
                .iter()
                .all(|point| equal_homogeneous_point(*first, *point))
        })
    });
    let edited = crate::edge_treatment_complex::sweep_extruded_cap_indexed(
        &transformed,
        plane,
        upper,
        axial_size,
        direction_denominator,
        round,
        collapsed_boundary_rail,
        &direction,
    )?;
    if overflow.get() {
        return Err("end sleeve direction exceeds exact arithmetic range");
    }
    let mut volumes = Vec::with_capacity(blocks.len());
    let mut nurbs = BTreeMap::new();
    let mut edited_ids = BTreeSet::new();
    for (id, spans) in edited.volumes {
        edited_ids.insert(id.clone());
        let restored: Vec<_> = spans
            .iter()
            .map(|b| unpermute_block(b, params, physical))
            .collect();
        if restored.len() == 2 {
            let assembled = crate::edge_treatment_complex::column_nurbs(&restored, param_axis)?;
            nurbs.insert(id.clone(), assembled);
        }
        volumes.push((id, restored));
    }
    for block in &blocks {
        if !edited_ids.contains(&block.id) {
            volumes.push((block.id.clone(), vec![block.clone()]));
        }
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
    crate::fixed_span_topology::verify(&blocks, &indexed)?;
    Ok(Some(TreatedColumn {
        volumes,
        nurbs,
        origin_z_mm: 0,
    }))
}
