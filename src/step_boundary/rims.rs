//! Compact the exchange view after planar face grouping. An intermediate
//! vertex must have exactly two visible edges, the same two incident faces
//! and the same tensor side on each non-planar face.
use super::*;
use crate::{boundary_shell::ShellEdge, host_planar_faces::PlanePresentation};
use std::collections::{BTreeMap, BTreeSet};
type Wire = Vec<(usize, bool)>;
type Planes = BTreeMap<usize, PlanePresentation>;
type Uses = Vec<(usize, Option<usize>)>;

fn visible(shell: &BoundaryShell, planes: &Planes) -> Vec<Uses> {
    let mut uses = vec![vec![]; shell.edges.len()];
    for (i, f) in shell.faces.iter().enumerate() {
        for (j, &(e, _)) in f.loop_edges.iter().enumerate() {
            let slot = if planes.contains_key(&i) {
                None
            } else {
                Some(f.loop_sides[j])
            };
            uses[e].push((i, slot))
        }
        if let Some(p) = planes.get(&i) {
            for &(e, _) in p.holes.iter().flatten() {
                uses[e].push((i, None))
            }
        }
    }
    uses
}

fn chains(shell: &BoundaryShell, uses: &[Uses]) -> Vec<Wire> {
    let mut adj = vec![vec![]; shell.vertices.len()];
    for (e, u) in uses.iter().enumerate() {
        if !u.is_empty() {
            for v in shell.edges[e].vertices {
                adj[v].push(e)
            }
        }
    }
    let mut visited = BTreeSet::new();
    let mut result = vec![];
    for (start, edges) in adj.iter().enumerate() {
        for &seed in edges {
            let tag = &uses[seed];
            if tag.len() != 2
                || edges.iter().filter(|&&e| uses[e] == *tag).count() == 2 && edges.len() == 2
            {
                continue;
            }
            let (mut vertex, mut edge) = (start, seed);
            let mut chain = vec![];
            while visited.insert(edge) {
                let ends = shell.edges[edge].vertices;
                let forward = ends[0] == vertex;
                chain.push((edge, forward));
                vertex = ends[usize::from(forward)];
                let [a, b] = adj[vertex].as_slice() else {
                    break;
                };
                edge = if edge == *a { *b } else { *a };
                if uses[edge] != *tag {
                    break;
                }
            }
            if chain.len() > 1 && vertex != start {
                result.push(chain)
            }
        }
    }
    result
}

fn joined(shell: &BoundaryShell, chain: &Wire) -> Option<(ShellEdge, usize)> {
    let degree = shell.edges[chain[0].0].controls.len() - 1;
    let mut controls = vec![];
    let mut vertices = [0; 2];
    for (j, &(e, fwd)) in chain.iter().enumerate() {
        let edge = &shell.edges[e];
        let mut net = edge.controls.clone();
        if net.len() != degree + 1 || net.iter().any(|h| h[3] != net[0][3]) {
            return None;
        }
        if !fwd {
            net.reverse()
        }
        if j == 0 {
            vertices[0] = edge.vertices[usize::from(!fwd)]
        }
        vertices[1] = edge.vertices[usize::from(fwd)];
        controls.extend(net.into_iter().skip(usize::from(j > 0)));
    }
    if degree == 1 {
        let seg =
            crate::nurbs_body::straight_segment::canonical_straight_segment(&controls).ok()??;
        controls = seg.controls.to_vec();
    }
    Some((ShellEdge { vertices, controls }, degree))
}

fn remap(wire: &mut Wire, map: &[(usize, bool)]) {
    for (e, d) in wire.iter_mut() {
        let (id, forward) = map[*e];
        *e = id;
        *d = *d == forward;
    }
    wire.dedup();
    if wire.len() > 1 && wire.first() == wire.last() {
        wire.pop();
    }
}

pub(crate) fn write(mut shell: BoundaryShell, mut planes: Planes) -> Result<String, &'static str> {
    let uses = visible(&shell, &planes);
    let mut map: Vec<_> = (0..shell.edges.len()).map(|i| (i, true)).collect();
    let mut degree = BTreeMap::new();
    let mut skip = BTreeSet::new();
    for c in chains(&shell, &uses) {
        let Some((edge, p)) = joined(&shell, &c) else {
            continue;
        };
        let id = c[0].0;
        for &(e, f) in &c {
            map[e] = (id, f);
            if e != id {
                skip.insert(e);
            }
        }
        shell.edges[id] = edge;
        degree.insert(id, p);
    }
    for f in &mut shell.faces {
        remap(&mut f.loop_edges, &map)
    }
    for p in planes.values_mut() {
        for w in &mut p.holes {
            remap(w, &map)
        }
    }
    let mut old = 0;
    shell.edges.retain(|_| {
        let keep = !uses[old].is_empty() && !skip.contains(&old);
        old += 1;
        keep
    });
    let mut degrees = vec![];
    for (e, u) in uses.iter().enumerate() {
        if !u.is_empty() && !skip.contains(&e) {
            map[e] = (degrees.len(), true);
            degrees.push(degree.get(&e).copied());
        }
    }
    for f in &mut shell.faces {
        remap(&mut f.loop_edges, &map)
    }
    for p in planes.values_mut() {
        for w in &mut p.holes {
            remap(w, &map)
        }
    }
    // Keep previously importable documents byte-compatible.
    const HOST_COMMAND_BYTES: usize = 1024 * 1024;
    let text = write_edges(&shell, false, 0, &planes, &degrees, false, [0; 3])?;
    if text.len() < HOST_COMMAND_BYTES {
        return Ok(text);
    }
    drop(text);
    write_edges(&shell, false, 0, &planes, &degrees, true, [0; 3])
}
