//! Exact combinatorial manifold audit for a finite trivariate parent subset.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

macro_rules! ensure {
    ($condition:expr, $($message:tt)+) => {{
        if !$condition {
            return Err(format!($($message)+));
        }
    }};
    ($condition:expr) => {{
        if !$condition {
            return Err(stringify!($condition).to_owned());
        }
    }};
}

macro_rules! ensure_eq {
    ($left:expr, $right:expr, $($message:tt)+) => {{
        if $left != $right {
            return Err(format!($($message)+));
        }
    }};
    ($left:expr, $right:expr) => {{
        if $left != $right {
            return Err(format!("{} != {}", stringify!($left), stringify!($right)));
        }
    }};
}

use crate::{
    incidence::{enumerate_faces, BlockSide, Orientation},
    nurbs_body::NurbsBody,
    nurbs_volume::BezierCellView,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct EdgeSpec {
    varying: usize,
    fixed: [bool; 2],
}

fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn edge_spec(varying: usize, bits: [bool; 3]) -> EdgeSpec {
    let fixed_axes = (0..3).filter(|axis| *axis != varying).collect::<Vec<_>>();
    EdgeSpec {
        varying,
        fixed: [bits[fixed_axes[0]], bits[fixed_axes[1]]],
    }
}

fn spec_bits(spec: EdgeSpec) -> [Option<bool>; 3] {
    let fixed_axes = (0..3)
        .filter(|axis| *axis != spec.varying)
        .collect::<Vec<_>>();
    let mut bits = [None; 3];
    bits[fixed_axes[0]] = Some(spec.fixed[0]);
    bits[fixed_axes[1]] = Some(spec.fixed[1]);
    bits
}

fn face_edges(side: &BlockSide) -> [EdgeSpec; 4] {
    let tangents = tangent_axes(side.axis);
    [
        edge_spec(tangents[0], {
            let mut bits = [false; 3];
            bits[side.axis] = side.upper;
            bits[tangents[1]] = false;
            bits
        }),
        edge_spec(tangents[1], {
            let mut bits = [false; 3];
            bits[side.axis] = side.upper;
            bits[tangents[0]] = true;
            bits
        }),
        edge_spec(tangents[0], {
            let mut bits = [false; 3];
            bits[side.axis] = side.upper;
            bits[tangents[1]] = true;
            bits
        }),
        edge_spec(tangents[1], {
            let mut bits = [false; 3];
            bits[side.axis] = side.upper;
            bits[tangents[0]] = false;
            bits
        }),
    ]
}

fn mapped_edge(
    first: &BlockSide,
    second: &BlockSide,
    orientation: Orientation,
    edge: EdgeSpec,
) -> EdgeSpec {
    let first_tangents = tangent_axes(first.axis);
    let second_tangents = tangent_axes(second.axis);
    let local_varying = first_tangents
        .iter()
        .position(|axis| *axis == edge.varying)
        .unwrap();
    let source_fixed = spec_bits(edge);
    let mut second_bits = [false; 3];
    second_bits[second.axis] = second.upper;
    let map_axis = |source_axis: usize| {
        if orientation.swap {
            1 - source_axis
        } else {
            source_axis
        }
    };
    let mapped_varying = map_axis(local_varying);
    let source_fixed_axis = 1 - local_varying;
    let mapped_fixed_axis = map_axis(source_fixed_axis);
    let flip = |source_axis: usize| {
        if source_axis == 0 {
            orientation.flip_first
        } else {
            orientation.flip_second
        }
    };
    let value = source_fixed[first_tangents[source_fixed_axis]].unwrap() ^ flip(source_fixed_axis);
    second_bits[second_tangents[mapped_fixed_axis]] = value;
    edge_spec(second_tangents[mapped_varying], second_bits)
}

fn mapped_corner(
    first: &BlockSide,
    second: &BlockSide,
    orientation: Orientation,
    corner: usize,
) -> usize {
    let first_tangents = tangent_axes(first.axis);
    let second_tangents = tangent_axes(second.axis);
    let mut first_bits = [false; 3];
    for axis in 0..3 {
        first_bits[axis] = corner & (1 << axis) != 0;
    }
    let mut second_bits = [false; 3];
    second_bits[second.axis] = second.upper;
    for source_axis in 0..2 {
        let output_axis = if orientation.swap {
            1 - source_axis
        } else {
            source_axis
        };
        let flip = if source_axis == 0 {
            orientation.flip_first
        } else {
            orientation.flip_second
        };
        second_bits[second_tangents[output_axis]] = first_bits[first_tangents[source_axis]] ^ flip;
    }
    (0..3)
        .map(|axis| usize::from(second_bits[axis]) << axis)
        .sum()
}

fn find(parent: &mut [usize], item: usize) -> usize {
    if parent[item] != item {
        parent[item] = find(parent, parent[item]);
    }
    parent[item]
}

fn union(parent: &mut [usize], a: usize, b: usize) {
    let ra = find(parent, a);
    let rb = find(parent, b);
    if ra != rb {
        parent[rb] = ra;
    }
}

fn local_blocks(
    body: &NurbsBody,
    parents: &BTreeSet<String>,
) -> Result<Vec<BezierCellView>, String> {
    let mut cells = Vec::new();
    for parent in body
        .parents
        .iter()
        .filter(|parent| parents.contains(&parent.id))
    {
        cells.extend(
            parent
                .extract_bezier()
                .map_err(|e| format!("{} span extraction: {e:?}", parent.id))?,
        );
    }
    Ok(cells)
}

fn connected(nodes: &[usize], graph: &BTreeMap<usize, Vec<usize>>) -> bool {
    let Some(seed) = nodes.first().copied() else {
        return false;
    };
    let mut seen = BTreeSet::new();
    let mut pending = VecDeque::from([seed]);
    while let Some(node) = pending.pop_front() {
        if seen.insert(node) {
            pending.extend(graph.get(&node).into_iter().flatten().copied());
        }
    }
    seen.len() == nodes.len()
}

fn edge_node(
    block_index: &BTreeMap<&str, usize>,
    specs: &[BTreeMap<EdgeSpec, usize>],
    side: &BlockSide,
    edge: EdgeSpec,
) -> usize {
    specs[block_index[side.block.as_str()]][&edge]
}

/// Verify that the extracted lower cell complex is connected and ball-like:
/// internal edge links are cycles, boundary edge links intervals, vertex links
/// are spheres/disks, and the oriented exterior is one shell with chi=2.
pub(super) fn certify_polygonal_three_ball(
    body: &NurbsBody,
    parents: &BTreeSet<String>,
) -> Result<(), String> {
    let cells = local_blocks(body, parents)?;
    ensure!(!cells.is_empty());
    let blocks = cells
        .iter()
        .map(|cell| cell.block.clone())
        .collect::<Vec<_>>();
    let incidence =
        enumerate_faces(&blocks).map_err(|error| format!("local exact incidence: {error}"))?;
    ensure!(
        incidence.collapsed.is_empty(),
        "witness has no collapsed cell faces"
    );
    let block_index = blocks
        .iter()
        .enumerate()
        .map(|(i, block)| (block.id.as_str(), i))
        .collect::<BTreeMap<_, _>>();

    let mut edge_specs = Vec::<BTreeMap<EdgeSpec, usize>>::new();
    let mut edge_occurrence = Vec::<(usize, EdgeSpec)>::new();
    let mut corner_vertex = (0..blocks.len() * 8).collect::<Vec<_>>();
    for cell in 0..blocks.len() {
        let mut specs = BTreeMap::new();
        for varying in 0..3 {
            for first in [false, true] {
                for second in [false, true] {
                    let spec = EdgeSpec {
                        varying,
                        fixed: [first, second],
                    };
                    let node = edge_occurrence.len();
                    specs.insert(spec, node);
                    edge_occurrence.push((cell, spec));
                }
            }
        }
        edge_specs.push(specs);
    }
    let mut edge_parent = (0..edge_occurrence.len()).collect::<Vec<_>>();
    let mut edge_adjacency = BTreeMap::<usize, Vec<usize>>::new();
    let mut internal_sides = BTreeSet::new();
    for link in &incidence.interfaces {
        internal_sides.insert(link.first.clone());
        internal_sides.insert(link.second.clone());
        for first_edge in face_edges(&link.first) {
            let second_edge = mapped_edge(&link.first, &link.second, link.orientation, first_edge);
            let a = edge_node(&block_index, &edge_specs, &link.first, first_edge);
            let b = edge_node(&block_index, &edge_specs, &link.second, second_edge);
            union(&mut edge_parent, a, b);
            edge_adjacency.entry(a).or_default().push(b);
            edge_adjacency.entry(b).or_default().push(a);
        }
        let a = block_index[link.first.block.as_str()];
        let b = block_index[link.second.block.as_str()];
        for corner in 0..8 {
            let mut bits = [false; 3];
            for axis in 0..3 {
                bits[axis] = corner & (1 << axis) != 0;
            }
            if bits[link.first.axis] == link.first.upper {
                union(
                    &mut corner_vertex,
                    a * 8 + corner,
                    b * 8 + mapped_corner(&link.first, &link.second, link.orientation, corner),
                );
            }
        }
    }
    let mut edge_roots = BTreeMap::<usize, Vec<usize>>::new();
    for node in 0..edge_occurrence.len() {
        let root = find(&mut edge_parent, node);
        edge_roots.entry(root).or_default().push(node);
    }
    for nodes in edge_roots.values() {
        ensure!(
            connected(nodes, &edge_adjacency),
            "edge link is disconnected"
        );
        let degrees = nodes
            .iter()
            .map(|node| edge_adjacency.get(node).map_or(0, Vec::len))
            .collect::<Vec<_>>();
        if degrees.iter().all(|degree| *degree == 2) {
            ensure!(nodes.len() >= 2, "interior edge link is degenerate");
        } else {
            ensure!(
                degrees.iter().all(|degree| *degree <= 2),
                "edge link branches"
            );
            ensure!(
                nodes.len() == 1 && degrees[0] == 0
                    || degrees.iter().filter(|degree| **degree == 1).count() == 2,
                "boundary edge link is not an interval"
            );
        }
    }

    let mut vertex_triangles = BTreeMap::<usize, Vec<[usize; 3]>>::new();
    for cell in 0..blocks.len() {
        for corner in 0..8 {
            let vertex = find(&mut corner_vertex, cell * 8 + corner);
            let mut bits = [false; 3];
            for axis in 0..3 {
                bits[axis] = corner & (1 << axis) != 0;
            }
            let mut incident = [0; 3];
            for varying in 0..3 {
                let fixed_axes = (0..3).filter(|axis| *axis != varying).collect::<Vec<_>>();
                let spec = EdgeSpec {
                    varying,
                    fixed: [bits[fixed_axes[0]], bits[fixed_axes[1]]],
                };
                incident[varying] = find(&mut edge_parent, edge_specs[cell][&spec]);
            }
            incident.sort();
            ensure!(
                incident.windows(2).all(|pair| pair[0] != pair[1]),
                "degenerate vertex link triangle"
            );
            vertex_triangles.entry(vertex).or_default().push(incident);
        }
    }
    for triangles in vertex_triangles.values() {
        let mut link_edges = BTreeMap::<(usize, usize), usize>::new();
        for triangle in triangles {
            for (a, b) in [
                (triangle[0], triangle[1]),
                (triangle[0], triangle[2]),
                (triangle[1], triangle[2]),
            ] {
                *link_edges
                    .entry(if a < b { (a, b) } else { (b, a) })
                    .or_default() += 1;
            }
        }
        ensure!(
            link_edges.values().all(|count| *count <= 2),
            "vertex-link edge has valence >2"
        );
        let mut graph = BTreeMap::<usize, Vec<usize>>::new();
        for &(a, b) in link_edges.keys() {
            graph.entry(a).or_default().push(b);
            graph.entry(b).or_default().push(a);
        }
        let nodes = graph.keys().copied().collect::<Vec<_>>();
        ensure!(connected(&nodes, &graph), "vertex link is disconnected");
        let boundary = link_edges
            .iter()
            .filter_map(|(&(a, b), count)| (*count == 1).then_some((a, b)))
            .collect::<Vec<_>>();
        let euler = nodes.len() as isize - link_edges.len() as isize + triangles.len() as isize;
        if boundary.is_empty() {
            ensure!(link_edges.values().all(|count| *count == 2));
            ensure_eq!(euler, 2, "interior vertex link is not a sphere");
        } else {
            let mut boundary_graph = BTreeMap::<usize, Vec<usize>>::new();
            for (a, b) in boundary {
                boundary_graph.entry(a).or_default().push(b);
                boundary_graph.entry(b).or_default().push(a);
            }
            let boundary_nodes = boundary_graph.keys().copied().collect::<Vec<_>>();
            ensure!(boundary_graph
                .values()
                .all(|neighbors| neighbors.len() == 2));
            ensure!(
                connected(&boundary_nodes, &boundary_graph),
                "vertex-link boundary is not one cycle"
            );
            ensure_eq!(euler, 1, "boundary vertex link is not a disk");
        }
    }

    let mut boundary_edge_uses = BTreeMap::<usize, (usize, isize)>::new();
    let mut boundary_faces = Vec::<[usize; 4]>::new();
    let mut boundary_vertices = BTreeSet::new();
    for side in &incidence.exterior {
        let cell = block_index[side.block.as_str()];
        let outward_positive = (side.axis == 1) != side.upper;
        let edges = face_edges(side);
        for (edge_index, spec) in edges.into_iter().enumerate() {
            let edge = find(&mut edge_parent, edge_specs[cell][&spec]);
            let mut bits = spec_bits(spec).map(|bit| bit.unwrap_or(false));
            bits[side.axis] = side.upper;
            let corner_index = |bits: [bool; 3]| {
                (0..3)
                    .map(|axis| usize::from(bits[axis]) << axis)
                    .sum::<usize>()
            };
            let start_corner = corner_index(bits);
            bits[spec.varying] = !bits[spec.varying];
            let end_corner = corner_index(bits);
            let start_vertex = find(&mut corner_vertex, cell * 8 + start_corner);
            let end_vertex = find(&mut corner_vertex, cell * 8 + end_corner);
            let increasing = if start_vertex < end_vertex { 1 } else { -1 };
            let parameter_direction = if edge_index < 2 { 1 } else { -1 };
            let face_orientation = if outward_positive { 1 } else { -1 };
            let entry = boundary_edge_uses.entry(edge).or_default();
            entry.0 += 1;
            entry.1 += increasing * parameter_direction * face_orientation;
        }
        boundary_faces.push(edges.map(|spec| find(&mut edge_parent, edge_specs[cell][&spec])));
        for corner in 0..8 {
            let bit = corner & (1 << side.axis) != 0;
            if bit == side.upper {
                boundary_vertices.insert(find(&mut corner_vertex, cell * 8 + corner));
            }
        }
    }
    ensure!(
        boundary_edge_uses
            .values()
            .all(|(uses, orientation)| *uses == 2 && *orientation == 0),
        "boundary shell edge incidence/orientation is not an opposite pair"
    );
    let mut face_graph = BTreeMap::<usize, Vec<usize>>::new();
    for i in 0..boundary_faces.len() {
        for j in i + 1..boundary_faces.len() {
            if boundary_faces[i]
                .iter()
                .any(|edge| boundary_faces[j].contains(edge))
            {
                face_graph.entry(i).or_default().push(j);
                face_graph.entry(j).or_default().push(i);
            }
        }
    }
    let boundary_face_ids = (0..boundary_faces.len()).collect::<Vec<_>>();
    ensure!(
        connected(&boundary_face_ids, &face_graph),
        "lower local boundary shell is disconnected"
    );
    let boundary_edges = boundary_edge_uses.len();
    let boundary_euler =
        boundary_vertices.len() as isize - boundary_edges as isize + boundary_faces.len() as isize;
    ensure_eq!(
        boundary_euler,
        2,
        "lower local boundary shell is not genus zero"
    );

    let vertex_count = (0..corner_vertex.len())
        .map(|i| find(&mut corner_vertex, i))
        .collect::<BTreeSet<_>>()
        .len();
    let edge_count = edge_roots.len();
    let face_count = incidence.interfaces.len() + incidence.exterior.len();
    let euler =
        vertex_count as isize - edge_count as isize + face_count as isize - blocks.len() as isize;
    ensure_eq!(euler, 1, "lower local cell complex is not a 3-ball");
    ensure_eq!(internal_sides.len(), incidence.interfaces.len() * 2);
    Ok(())
}
