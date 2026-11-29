//! Recover a source cap's circular-return descriptor from inherited boundary rails.
//!
//! The current edited shell is not classified by fixture coordinates.  Each
//! selected edge must have an exact whole-net match in the audited root shell,
//! after the declared axial translation.  The existing circular-return
//! classifier then verifies that those root edges form the registered inside
//! arc and its two tangent straight runs.

use crate::{
    boundary_shell::{boundary_shell, BoundaryShell},
    edge_treatment_return::CircularReturn,
    exact::normalize_homogeneous,
    json::Json,
};

fn normalized_edge(
    edge: &crate::boundary_shell::ShellEdge,
    z_shift: i64,
) -> Option<Vec<[i128; 4]>> {
    if edge.controls.is_empty() {
        return None;
    }
    let net: Vec<[i128; 4]> = edge
        .controls
        .iter()
        .map(|h| {
            let z =
                i128::from(h[2]).checked_add(i128::from(z_shift).checked_mul(i128::from(h[3]))?)?;
            Some([i128::from(h[0]), i128::from(h[1]), z, i128::from(h[3])])
        })
        .collect::<Option<_>>()?;
    normalize_homogeneous(&net).ok()
}

fn same_net(a: &[[i128; 4]], b: &[[i128; 4]]) -> bool {
    a == b || a.iter().rev().copied().eq(b.iter().copied())
}

/// Recover the root circular return for selected edges in a translated child
/// shell. `origin_z` is the exact integer translation applied to the child.
/// Returns `None` unless every selected edge has one unique full control-net
/// match and the root classifier certifies the complete tangent chain.
pub(super) fn inherited_return(
    root: &Json,
    current: &BoundaryShell,
    edges: &[usize],
    origin_z: i64,
) -> Option<CircularReturn> {
    if edges.is_empty() {
        return None;
    }
    let root_shell = boundary_shell(root).ok()?;
    let mut root_edges = Vec::with_capacity(edges.len());
    for &index in edges {
        let child = normalized_edge(current.edges.get(index)?, origin_z)?;
        let matches: Vec<_> = root_shell
            .edges
            .iter()
            .enumerate()
            .filter_map(|(i, candidate)| {
                let source = normalized_edge(candidate, 0)?;
                same_net(&child, &source).then_some(i)
            })
            .collect();
        if matches.len() != 1 {
            return None;
        }
        root_edges.push(matches[0]);
    }
    root_edges.sort_unstable();
    root_edges.dedup();
    if root_edges.len() != edges.len() {
        return None;
    }
    let curves: Vec<_> = root_edges.iter().copied()
        .filter(|&index| root_shell.edges[index].controls.len() > 2)
        .collect();
    let rail = CircularReturn::identify(root, &root_shell, &curves)?;
    // The existing return construction also offsets its tangent continuations.
    // Authorize it only for the entire set of creases that it will move.
    let z = root_shell.edges[*curves.first()?].controls[0];
    let plan = crate::edge_treatment_plan::crease_plan(&root_shell).ok()?;
    let mut moved: Vec<_> = plan.segments.into_iter().filter(|&index| {
        root_shell.edges[index].controls.iter().all(|h|
            i128::from(h[2])*i128::from(z[3]) == i128::from(z[2])*i128::from(h[3])
            && rail.direction(*h) != [0,0])
    }).collect();
    moved.sort_unstable();
    (moved == root_edges).then_some(rail)
}
