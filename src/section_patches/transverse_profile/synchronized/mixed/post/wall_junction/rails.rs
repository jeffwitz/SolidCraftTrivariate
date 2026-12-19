//! Trace the actual two-wall edges, not all chords between marked vertices.
use super::*;

/// Oriented cubic edge spans, in traversal order. Indices address Spline.rows
/// on the same working mesh, not a control ID or a physical coordinate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rail {
    pub walls: [usize; 2],
    pub spans: Vec<[usize; 4]>,
}

const TRI: [[usize; 4]; 3] = [[0, 1, 3, 6], [6, 7, 8, 9], [9, 5, 2, 0]];
const QUAD: [[usize; 4]; 4] = [
    [0, 1, 2, 3],
    [3, 7, 11, 15],
    [15, 14, 13, 12],
    [12, 8, 4, 0],
];

pub(super) fn trace(
    mesh: &Mesh,
    labels: &Labels,
    ids: &[usize],
    walls: &BTreeMap<usize, BTreeSet<usize>>,
) -> Result<Vec<Rail>> {
    let mut sides = BTreeMap::<_, Vec<_>>::new();
    for (&(i, axis, high), &label) in labels {
        let face = mesh.elements[i].face(axis, high)?;
        let edges: &[_] = if face.len() == 10 { &TRI } else { &QUAD };
        for edge in edges {
            let mut key = edge.map(|j| ids[face[j]]);
            if key[0] == key[3] {
                return Err("wall_collapsed_edge");
            }
            if key[0] > key[3] {
                key.reverse();
            }
            sides.entry(key).or_default().push(label);
        }
    }
    let mut links = BTreeMap::<usize, Vec<_>>::new();
    let mut edges = Vec::new();
    for (span, pair) in sides {
        if pair.len() != 2 {
            return Err("wall_nonmanifold_edge");
        }
        let (Some(a), Some(b)) = (pair[0], pair[1]) else {
            continue;
        };
        if a == b {
            continue;
        }
        for v in [span[0], span[3]] {
            links.entry(v).or_default().push(edges.len());
        }
        edges.push(([a.min(b), a.max(b)], span));
    }
    let stop = |v: usize| links[&v].len() != 2 || walls[&v].len() != 2;
    let mut seen = vec![false; edges.len()];
    let mut rails = Vec::new();
    // Walk outward from all terminals first. Only cycles remain on pass two.
    for terminal in [true, false] {
        for (&start, incident) in &links {
            if stop(start) != terminal {
                continue;
            }
            for &first in incident {
                if seen[first] {
                    continue;
                }
                let mut rail = Rail {
                    walls: edges[first].0,
                    spans: vec![],
                };
                let (mut v, mut i) = (start, first);
                while !seen[i] {
                    seen[i] = true;
                    let (pair, mut span) = edges[i];
                    if pair != rail.walls {
                        return Err("wall_rail_identity");
                    }
                    if span[0] != v {
                        span.reverse();
                    }
                    rail.spans.push(span);
                    v = span[3];
                    if stop(v) {
                        break;
                    }
                    let next = &links[&v];
                    i = if next[0] == i { next[1] } else { next[0] };
                }
                rails.push(rail);
            }
        }
    }
    Ok(rails)
}
