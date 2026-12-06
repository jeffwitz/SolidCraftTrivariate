//! Merge exact straight segments into selectable host design edges.
use crate::{
    boundary_shell::{BoundaryShell, ShellEdge},
    constraint_system::Ratio,
    host_planar_faces::PlanePresentation,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum LoopRef {
    Outer(usize),
    Hole(usize, usize),
}

#[derive(Debug, Clone, Copy)]
struct Use {
    location: LoopRef,
}

fn each_loop<'a>(
    shell: &'a BoundaryShell,
    groups: &'a BTreeMap<usize, PlanePresentation>,
) -> Vec<(LoopRef, &'a [(usize, bool)])> {
    let mut loops = Vec::new();
    for (face, item) in shell.faces.iter().enumerate() {
        loops.push((LoopRef::Outer(face), item.loop_edges.as_slice()));
        if let Some(group) = groups.get(&face) {
            for (hole, ring) in group.holes.iter().enumerate() {
                loops.push((LoopRef::Hole(face, hole), ring.as_slice()));
            }
        }
    }
    loops
}

fn edge_uses(
    shell: &BoundaryShell,
    groups: &BTreeMap<usize, PlanePresentation>,
) -> BTreeMap<usize, Vec<Use>> {
    let mut uses = BTreeMap::<usize, Vec<Use>>::new();
    for (location, ring) in each_loop(shell, groups) {
        for &(edge, _) in ring {
            uses.entry(edge).or_default().push(Use { location });
        }
    }
    uses
}

fn directed_vertices(edge: &ShellEdge, forward: bool) -> (usize, usize) {
    if forward {
        (edge.vertices[0], edge.vertices[1])
    } else {
        (edge.vertices[1], edge.vertices[0])
    }
}

fn directed_controls(edge: &ShellEdge, forward: bool) -> Vec<[i64; 4]> {
    let mut controls = edge.controls.clone();
    if !forward {
        controls.reverse();
    }
    controls
}

fn coordinate(point: [i64; 4]) -> Result<[Ratio; 3], &'static str> {
    if point[3] <= 0 {
        return Err("invalid host edge weight");
    }
    Ok([
        Ratio::new(i128::from(point[0]), i128::from(point[3]))?,
        Ratio::new(i128::from(point[1]), i128::from(point[3]))?,
        Ratio::new(i128::from(point[2]), i128::from(point[3]))?,
    ])
}

fn is_monotone_line(controls: &[[i64; 4]]) -> Result<bool, &'static str> {
    if controls.len() < 2 {
        return Ok(false);
    }
    let points = controls
        .iter()
        .copied()
        .map(coordinate)
        .collect::<Result<Vec<_>, _>>()?;
    let start = points[0];
    let end = *points.last().ok_or("empty host edge controls")?;
    let delta = [
        end[0].checked_sub(start[0])?,
        end[1].checked_sub(start[1])?,
        end[2].checked_sub(start[2])?,
    ];
    let axis = (0..3).find(|&i| delta[i] != Ratio::zero());
    let Some(axis) = axis else { return Ok(false) };
    for point in &points {
        let offset = [
            point[0].checked_sub(start[0])?,
            point[1].checked_sub(start[1])?,
            point[2].checked_sub(start[2])?,
        ];
        let cross = [
            delta[1]
                .checked_mul(offset[2])?
                .checked_sub(delta[2].checked_mul(offset[1])?)?,
            delta[2]
                .checked_mul(offset[0])?
                .checked_sub(delta[0].checked_mul(offset[2])?)?,
            delta[0]
                .checked_mul(offset[1])?
                .checked_sub(delta[1].checked_mul(offset[0])?)?,
        ];
        if cross.iter().any(|value| *value != Ratio::zero()) {
            return Ok(false);
        }
    }
    let forward = delta[axis].cmp_value(&Ratio::zero()).is_gt();
    Ok(points.windows(2).all(|pair| {
        let order = pair[0][axis].cmp_value(&pair[1][axis]);
        if forward {
            !order.is_gt()
        } else {
            !order.is_lt()
        }
    }))
}

fn loop_mut<'a>(
    shell: &'a mut BoundaryShell,
    groups: &'a mut BTreeMap<usize, PlanePresentation>,
    location: LoopRef,
) -> Option<&'a mut Vec<(usize, bool)>> {
    match location {
        LoopRef::Outer(face) => Some(&mut shell.faces.get_mut(face)?.loop_edges),
        LoopRef::Hole(face, hole) => groups.get_mut(&face)?.holes.get_mut(hole),
    }
}

fn replace_pair(
    ring: &mut Vec<(usize, bool)>,
    first: usize,
    second: usize,
    keep: usize,
    merged_forward: bool,
) -> bool {
    if ring.len() < 2 {
        return false;
    }
    for i in 0..ring.len() {
        let j = (i + 1) % ring.len();
        if ring[i].0 == first && ring[j].0 == second {
            if j == 0 {
                ring.pop();
                ring[0] = (keep, merged_forward);
            } else {
                ring[i] = (keep, merged_forward);
                ring.remove(j);
            }
            return true;
        }
    }
    false
}

fn reindex_after_remove(
    shell: &mut BoundaryShell,
    groups: &mut BTreeMap<usize, PlanePresentation>,
    removed: usize,
) {
    for item in &mut shell.faces {
        for (edge, _) in &mut item.loop_edges {
            if *edge > removed {
                *edge -= 1;
            }
        }
    }
    for group in groups.values_mut() {
        for ring in &mut group.holes {
            for (edge, _) in ring {
                if *edge > removed {
                    *edge -= 1;
                }
            }
        }
    }
    shell.edges.remove(removed);
}

fn merge_pair(
    shell: &mut BoundaryShell,
    groups: &mut BTreeMap<usize, PlanePresentation>,
    a: usize,
    b: usize,
    keep: usize,
    drop: usize,
) -> Result<bool, &'static str> {
    let loops = each_loop(shell, groups);
    let mut owners = BTreeSet::new();
    for (location, ring) in &loops {
        if ring.iter().any(|(edge, _)| *edge == a || *edge == b) {
            owners.insert(match location {
                LoopRef::Outer(face) | LoopRef::Hole(face, _) => *face,
            });
        }
    }
    if owners.len() != 2 {
        return Ok(false);
    }
    let all_loops = loops
        .into_iter()
        .filter(|(location, _)| match location {
            LoopRef::Outer(face) | LoopRef::Hole(face, _) => owners.contains(face),
        })
        .map(|(location, ring)| (location, ring.to_vec()))
        .collect::<Vec<_>>();
    let mut paths = Vec::new();
    for (location, ring) in all_loops {
        for i in 0..ring.len() {
            let j = (i + 1) % ring.len();
            let x = ring[i];
            let y = ring[j];
            if (x.0 == a && y.0 == b) || (x.0 == b && y.0 == a) {
                let (start, mid) = directed_vertices(&shell.edges[x.0], x.1);
                let (mid_next, end) = directed_vertices(&shell.edges[y.0], y.1);
                if mid != mid_next || start == end {
                    continue;
                }
                paths.push((location, x, y, start, end));
                break;
            }
        }
    }
    if paths.len() != 2 || paths[0].3 != paths[1].4 || paths[0].4 != paths[1].3 {
        return Ok(false);
    }
    let (start, end) = (paths[0].3, paths[0].4);
    let mut path = directed_controls(&shell.edges[paths[0].1 .0], paths[0].1 .1);
    path.extend(
        directed_controls(&shell.edges[paths[0].2 .0], paths[0].2 .1)
            .into_iter()
            .skip(1),
    );
    if !is_monotone_line(&path)? {
        return Ok(false);
    }
    let start_control = *path.first().ok_or("empty merged host edge")?;
    let end_control = *path.last().ok_or("empty merged host edge")?;
    for (location, x, y, _, _) in paths {
        let forward = directed_vertices(&shell.edges[x.0], x.1).0 == start;
        let ring = loop_mut(shell, groups, location).ok_or("missing host edge loop")?;
        if !replace_pair(ring, x.0, y.0, keep, forward) {
            return Ok(false);
        }
    }
    shell.edges[keep] = ShellEdge {
        vertices: [start, end],
        controls: vec![start_control, end_control],
    };
    reindex_after_remove(shell, groups, drop);
    Ok(true)
}

/// Merge only exact, monotone line segments that form one host design edge.
pub(crate) fn merge(
    shell: &mut BoundaryShell,
    groups: &mut BTreeMap<usize, PlanePresentation>,
) -> Result<(), &'static str> {
    loop {
        let uses = edge_uses(shell, groups);
        let mut vertex_edges = BTreeMap::<usize, BTreeSet<usize>>::new();
        for &edge in uses.keys() {
            for vertex in shell.edges[edge].vertices {
                vertex_edges.entry(vertex).or_default().insert(edge);
            }
        }
        let mut candidates = Vec::new();
        for (&a, a_uses) in &uses {
            if a_uses.len() != 2 {
                continue;
            }
            let af: BTreeSet<_> = a_uses
                .iter()
                .map(|u| match u.location {
                    LoopRef::Outer(f) | LoopRef::Hole(f, _) => f,
                })
                .collect();
            if af.len() != 2 {
                continue;
            }
            for vertex in shell.edges[a].vertices {
                if vertex_edges.get(&vertex).map(BTreeSet::len) != Some(2) {
                    continue;
                }
                let b = *vertex_edges[&vertex].iter().find(|&&e| e != a).unwrap();
                let Some(b_uses) = uses.get(&b) else { continue };
                if b_uses.len() != 2 {
                    continue;
                }
                let bf: BTreeSet<_> = b_uses
                    .iter()
                    .map(|u| match u.location {
                        LoopRef::Outer(f) | LoopRef::Hole(f, _) => f,
                    })
                    .collect();
                if af != bf {
                    continue;
                }
                let keep = a.min(b);
                let drop = a.max(b);
                candidates.push((a, b, keep, drop));
            }
        }
        let mut changed = false;
        for (a, b, keep, drop) in candidates {
            if merge_pair(shell, groups, a, b, keep, drop)? {
                changed = true;
                break;
            }
        }
        if !changed {
            return Ok(());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_shell::ShellFace;

    fn point(x: i64, y: i64) -> [i128; 4] {
        [i128::from(x), i128::from(y), 0, 1]
    }

    fn edge(a: usize, b: usize, vertices: &[[i128; 4]]) -> ShellEdge {
        let control = |vertex: usize| vertices[vertex].map(|v| i64::try_from(v).unwrap());
        ShellEdge {
            vertices: [a, b],
            controls: vec![control(a), control(b)],
        }
    }

    fn shell(collinear: bool) -> (BoundaryShell, BTreeMap<usize, PlanePresentation>) {
        let vertices = vec![
            point(0, 0),
            point(1, if collinear { 0 } else { 1 }),
            point(2, 0),
            point(2, 1),
            point(0, 1),
            point(1, -1),
        ];
        let edges = vec![
            edge(0, 1, &vertices),
            edge(1, 2, &vertices),
            edge(2, 3, &vertices),
            edge(3, 4, &vertices),
            edge(4, 0, &vertices),
            edge(0, 5, &vertices),
            edge(5, 2, &vertices),
        ];
        let face = |loop_edges| ShellFace {
            feature: String::new(),
            block: String::new(),
            side: String::new(),
            degrees: [1, 1],
            controls: vec![],
            loop_edges,
            loop_sides: vec![],
            same_sense: true,
            knots: None,
        };
        let shell = BoundaryShell {
            vertices,
            edges,
            faces: vec![
                face(vec![(0, true), (1, true), (2, true), (3, true), (4, true)]),
                face(vec![(1, false), (0, false), (5, true), (6, true)]),
            ],
            exterior_count: 1,
            components: vec![vec![0, 1]],
        };
        let groups = [0, 1]
            .into_iter()
            .map(|face| {
                (
                    face,
                    PlanePresentation {
                        normal: (2, true),
                        holes: vec![],
                    },
                )
            })
            .collect();
        (shell, groups)
    }

    #[test]
    fn merges_two_exact_straight_segments_on_both_face_loops() {
        let (mut shell, mut groups) = shell(true);
        merge(&mut shell, &mut groups).unwrap();
        assert_eq!(shell.edges.len(), 6);
        assert_eq!(shell.edges[0].vertices, [0, 2]);
        assert_eq!(shell.faces[0].loop_edges.len(), 4);
        assert_eq!(shell.faces[1].loop_edges.len(), 3);
        assert_eq!(shell.faces[0].loop_edges[0], (0, true));
        assert_eq!(shell.faces[1].loop_edges[0], (0, false));
    }

    #[test]
    fn leaves_a_bend_split_on_the_original_vertices() {
        let (mut shell, mut groups) = shell(false);
        merge(&mut shell, &mut groups).unwrap();
        assert_eq!(shell.edges.len(), 7);
        assert_eq!(shell.faces[0].loop_edges.len(), 5);
        assert_eq!(shell.faces[1].loop_edges.len(), 4);
    }
}
