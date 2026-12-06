//! Select exterior crease segments before inserting treatment control rows.
//! A common tangent plane is tested as a homogeneous polynomial identity.
use crate::boundary_shell::{BoundaryShell, ShellFace};
use std::collections::BTreeSet;

type H = [i64; 4];

/// Segments indexing the edges of the audited shell, and their vertex incidences.
pub struct CreasePlan {
    pub segments: Vec<usize>,
    pub vertex_segments: Vec<Vec<usize>>,
}

/// A user-visible topological reference on an audited trivariate boundary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EdgeSelection {
    /// Select one logical design face and treat its boundary chains.
    Face { feature: String },
    /// Select a boundary edge segment using its owning block face and loop slot.
    Edge {
        block: String,
        side: String,
        loop_edge: usize,
    },
    /// A single host edge whose topological representation spans several
    /// consecutive design-edge segments.
    EdgeChain { edges: Vec<EdgeReference> },
    /// Apply a single treatment to a flat set of selections on the same solid.
    Group(Vec<EdgeSelection>),
    /// Select an exact boundary vertex by homogeneous world coordinate `(xw,yw,zw,w)`.
    Point { homogeneous: [i128; 4] },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeReference {
    pub block: String,
    pub side: String,
    pub loop_edge: usize,
}

/// Resolved boundary edges. Edge indices refer to the exact `BoundaryShell`
/// used to create this plan; source selection is retained for feature history.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgeTreatmentSelectionPlan {
    pub selection: EdgeSelection,
    pub edges: Vec<usize>,
    pub vertices: Vec<usize>,
}

type FacePair = (String, String);

fn face_pair(shell: &BoundaryShell, uses: &[usize]) -> Result<FacePair, &'static str> {
    let [first, second] = uses else {
        return Err("selected boundary edge does not have two incident faces");
    };
    let mut pair = [
        shell.faces[*first].feature.clone(),
        shell.faces[*second].feature.clone(),
    ];
    pair.sort();
    Ok((pair[0].clone(), pair[1].clone()))
}

fn normalize_point(mut point: [i128; 4]) -> Result<[i128; 4], &'static str> {
    if point[3] == 0 || point.contains(&i128::MIN) {
        return Err("selected point must have a finite nonzero homogeneous weight");
    }
    if point[3] < 0 {
        point = point.map(|x| -x);
    }
    let mut g = 0_i128;
    for value in point {
        let mut a = value.abs();
        while a != 0 {
            (g, a) = (a, g % a);
        }
    }
    if g == 0 {
        return Err("selected point has no finite coordinates");
    }
    Ok(point.map(|x| x / g))
}

fn expand_chain(
    shell: &BoundaryShell,
    seed: usize,
    pair: &FacePair,
    pairs: &[FacePair],
    incident: &[Vec<usize>],
) -> BTreeSet<usize> {
    let mut selected = BTreeSet::new();
    let mut pending = vec![seed];
    while let Some(edge) = pending.pop() {
        if !selected.insert(edge) {
            continue;
        }
        for vertex in shell.edges[edge].vertices {
            let adjacent: Vec<_> = incident[vertex]
                .iter()
                .copied()
                .filter(|&candidate| &pairs[candidate] == pair)
                .collect();
            if adjacent.len() == 2 {
                pending.extend(adjacent.into_iter().filter(|&candidate| candidate != edge));
            }
        }
    }
    selected
}

/// Resolve a face, edge, or exact point selection to connected design-edge
/// chains on an audited trivariate shell. This is selection planning only; it
/// does not claim that a requested treatment is constructible on those edges.
pub fn resolve_edge_selection(
    shell: &BoundaryShell,
    selection: EdgeSelection,
) -> Result<EdgeTreatmentSelectionPlan, &'static str> {
    if let EdgeSelection::Group(items) = &selection {
        if items.is_empty() {
            return Err("selected design group must not be empty");
        }
        let mut edges = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        for item in items {
            if matches!(item, EdgeSelection::Group(_)) {
                return Err("nested design groups are not supported");
            }
            let plan = resolve_edge_selection(shell, item.clone())?;
            edges.extend(plan.edges);
            vertices.extend(plan.vertices);
        }
        return Ok(EdgeTreatmentSelectionPlan {
            selection,
            edges: edges.into_iter().collect(),
            vertices: vertices.into_iter().collect(),
        });
    }
    let mut edge_uses = vec![Vec::new(); shell.edges.len()];
    for (face_index, face) in shell.faces.iter().enumerate() {
        for &(edge, _) in &face.loop_edges {
            edge_uses
                .get_mut(edge)
                .ok_or("selected shell face references an unknown edge")?
                .push(face_index);
        }
    }
    let pairs = edge_uses
        .iter()
        .map(|uses| face_pair(shell, uses))
        .collect::<Result<Vec<_>, _>>()?;
    let mut incident = vec![Vec::new(); shell.vertices.len()];
    for (edge_index, edge) in shell.edges.iter().enumerate() {
        for vertex in edge.vertices {
            incident
                .get_mut(vertex)
                .ok_or("selected shell edge references an unknown vertex")?
                .push(edge_index);
        }
    }

    let mut seeds = BTreeSet::new();
    let mut selected_vertices = BTreeSet::new();
    match &selection {
        EdgeSelection::Face { feature } => {
            if feature.is_empty() {
                return Err("selected face feature must not be empty");
            }
            let faces: Vec<_> = shell
                .faces
                .iter()
                .enumerate()
                .filter(|(_, face)| &face.feature == feature)
                .map(|(index, _)| index)
                .collect();
            if faces.is_empty() {
                return Err("selected design face does not exist");
            }
            for face_index in faces {
                let face = &shell.faces[face_index];
                for &(edge, _) in &face.loop_edges {
                    if pairs[edge].0 != pairs[edge].1 {
                        seeds.insert(edge);
                    }
                }
            }
        }
        EdgeSelection::Edge {
            block,
            side,
            loop_edge,
        } => {
            let matches: Vec<_> = shell
                .faces
                .iter()
                .filter(|face| &face.block == block && &face.side == side)
                .collect();
            let [face] = matches.as_slice() else {
                return Err("selected block face does not exist or is ambiguous");
            };
            let (edge, _) = face
                .loop_edges
                .get(*loop_edge)
                .ok_or("selected face edge ordinal is out of range")?;
            seeds.insert(*edge);
        }
        EdgeSelection::EdgeChain { edges: references } => {
            if references.is_empty() {
                return Err("selected design edge chain must not be empty");
            }
            for reference in references {
                let matches: Vec<_> = shell
                    .faces
                    .iter()
                    .filter(|face| face.block == reference.block && face.side == reference.side)
                    .collect();
                let [face] = matches.as_slice() else {
                    return Err("selected block face does not exist or is ambiguous");
                };
                let (edge, _) = face
                    .loop_edges
                    .get(reference.loop_edge)
                    .ok_or("selected face edge ordinal is out of range")?;
                seeds.insert(*edge);
            }
        }
        EdgeSelection::Point { homogeneous } => {
            let point = normalize_point(*homogeneous)?;
            let vertices: Vec<_> = shell
                .vertices
                .iter()
                .enumerate()
                .filter(|(_, vertex)| **vertex == point)
                .map(|(index, _)| index)
                .collect();
            let [vertex] = vertices.as_slice() else {
                return Err("selected point is not a unique boundary vertex");
            };
            selected_vertices.insert(*vertex);
            seeds.extend(incident[*vertex].iter().copied());
        }
        EdgeSelection::Group(_) => unreachable!("handled before segment resolution"),
    }
    if seeds.is_empty() {
        return Err("selection has no boundary edges to treat");
    }
    let mut edges = BTreeSet::new();
    for seed in seeds {
        edges.extend(expand_chain(shell, seed, &pairs[seed], &pairs, &incident));
    }
    for &edge in &edges {
        selected_vertices.extend(shell.edges[edge].vertices);
    }
    Ok(EdgeTreatmentSelectionPlan {
        selection,
        edges: edges.into_iter().collect(),
        vertices: selected_vertices.into_iter().collect(),
    })
}

const MODULI: [i64; 23] = [
    32749, 32719, 32717, 32713, 32707, 32693, 32687, 32653, 32647, 32633, 32621, 32611, 32609,
    32603, 32587, 32579, 32573, 32569, 32563, 32561, 32537, 32533, 32531,
];

// Return the adjacent interior row in the shell edge's direction.
pub(crate) fn adjacent(face: &ShellFace, side: usize, forward: bool) -> Vec<H> {
    face_row(face, side, forward, 1)
}

pub(crate) fn face_row(face: &ShellFace, side: usize, forward: bool, depth: usize) -> Vec<H> {
    let [p, q] = face.degrees;
    let at = |i, j| face.controls[i * (q + 1) + j];
    let side = if face.same_sense { side } else { 3 - side };
    let mut row: Vec<_> = match side {
        0 => (0..=p).map(|i| at(i, depth)).collect(),
        1 => (0..=q).map(|j| at(p - depth, j)).collect(),
        2 => (0..=p).rev().map(|i| at(i, q - depth)).collect(),
        _ => (0..=q).rev().map(|j| at(depth, j)).collect(),
    };
    if face.same_sense != forward {
        row.reverse();
    }
    row
}

// A rail may have zero transverse speed at the boundary. If the preceding
// rows are common projective multiples of the boundary, the first distinct
// row spans the first nonzero projective transverse derivative with it.
pub(crate) fn limiting_row(
    face: &ShellFace,
    side: usize,
    forward: bool,
) -> Result<Vec<H>, &'static str> {
    let intrinsic_side = if face.same_sense { side } else { 3 - side };
    let depth = face.degrees[1 - intrinsic_side % 2];
    let row = adjacent(face, side, forward);
    if depth == 1 {
        return Ok(row);
    }
    let widen = |row: &[H]| row.iter().map(|h| h.map(i128::from)).collect::<Vec<_>>();
    let boundary = widen(&face_row(face, side, forward, 0));
    let mut interior = row;
    for k in 2..=depth {
        if !crate::exact::homogeneous_nets_equal(&boundary, &widen(&interior))? {
            break;
        }
        interior = face_row(face, side, forward, k);
    }
    Ok(interior)
}

// Homogeneous evaluation at k/12, with the scalar denominator cleared.
fn sample(net: &[H], k: i64, modulus: i64) -> H {
    let mut work = [[0; 4]; 4];
    for (i, h) in net.iter().enumerate() {
        work[i] = h.map(|v| v.rem_euclid(modulus));
    }
    for n in (1..net.len()).rev() {
        for j in 0..n {
            work[j] =
                std::array::from_fn(|d| ((12 - k) * work[j][d] + k * work[j + 1][d]) % modulus);
        }
    }
    work[0]
}

fn tangent_planes_coincide(edge: &[H], a: &[H], b: &[H]) -> bool {
    // In projective 3-space the edge point E, tangent E', and either interior
    // row span the incident tangent plane. det(E,E',A,B) has degree <= 11.
    // 12 distinct parameters suffice. Scaled sample coordinates are below
    // 2^75 (i64 nets, degree <= 3). |det| < 24*2^300; the product of these
    // distinct primes exceeds 2^322. Zero in every residue is thus exact.
    for modulus in MODULI {
        let deriv: Vec<H> = edge
            .windows(2)
            .map(|w| {
                std::array::from_fn(|d| (w[1][d] % modulus - w[0][d] % modulus).rem_euclid(modulus))
            })
            .collect();
        for k in 0..12 {
            let e = sample(edge, k, modulus);
            let t = sample(&deriv, k, modulus);
            let x = sample(a, k, modulus);
            let y = sample(b, k, modulus);
            let minor = |m: H, n: H, i: usize, j: usize| (m[i] * n[j] - m[j] * n[i]) % modulus;
            let mut determinant = 0;
            for (i, j, l, h, sign) in [
                (0, 1, 2, 3, 1),
                (0, 2, 1, 3, -1),
                (0, 3, 1, 2, 1),
                (1, 2, 0, 3, 1),
                (1, 3, 0, 2, -1),
                (2, 3, 0, 1, 1),
            ] {
                determinant += sign * minor(e, t, i, j) * minor(x, y, l, h);
            }
            if determinant % modulus != 0 {
                return false;
            }
        }
    }
    true
}

/// Select joins with distinct tangent planes somewhere in the open segment.
/// The shell must come from locally regular, face-conforming native blocks.
pub fn crease_plan(shell: &BoundaryShell) -> Result<CreasePlan, &'static str> {
    let mut rows = vec![Vec::new(); shell.edges.len()];
    for face in &shell.faces {
        if !(3..=4).contains(&face.loop_edges.len())
            || face.loop_sides.len() != face.loop_edges.len()
            || face.degrees.iter().any(|&d| !(1..=3).contains(&d))
            || face.controls.len() != (face.degrees[0] + 1) * (face.degrees[1] + 1)
        {
            return Err("invalid tensor face");
        }
        for (&side, &(edge, forward)) in face.loop_sides.iter().zip(&face.loop_edges) {
            if side > 3 {
                return Err("invalid tensor face side map");
            }
            rows.get_mut(edge)
                .ok_or("unknown shell edge")?
                .push(limiting_row(face, side, forward)?);
        }
    }
    let mut segments = Vec::new();
    let mut vertex_segments = vec![Vec::new(); shell.vertices.len()];
    for (i, edge) in shell.edges.iter().enumerate() {
        let [a, b] = rows[i].as_slice() else {
            return Err("edge requires two incident faces");
        };
        if !(2..=4).contains(&edge.controls.len()) {
            return Err("invalid shell edge degree");
        }
        if !tangent_planes_coincide(&edge.controls, a, b) {
            segments.push(i);
            for v in edge.vertices {
                vertex_segments
                    .get_mut(v)
                    .ok_or("unknown endpoint")?
                    .push(i);
            }
        }
    }
    Ok(CreasePlan {
        segments,
        vertex_segments,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boundary_shell::ShellEdge;

    fn pole_face(
        loop_edges: Vec<(usize, bool)>,
        loop_sides: Vec<usize>,
        same_sense: bool,
    ) -> ShellFace {
        ShellFace {
            feature: String::from("face"),
            block: String::from("block"),
            side: String::from("side"),
            degrees: [1, 1],
            controls: vec![[0, 0, 0, 1], [0, 1, 0, 1], [0, 0, 0, 1], [1, 0, 0, 1]],
            loop_edges,
            loop_sides,
            same_sense,
            knots: None,
        }
    }

    #[test]
    fn a_crease_can_be_tangent_at_its_midpoint() {
        let e = [[0, 0, 0, 1], [1, 0, 0, 1], [2, 0, 0, 1]];
        let a = [[0, 1, 0, 1], [1, 1, 0, 1], [2, 1, 0, 1]];
        let b = [[0, -1, 1, 1], [1, -1, -1, 1], [2, -1, 1, 1]];
        assert!(tangent_planes_coincide(
            &e,
            &a,
            &[[0, -1, 0, 1], [2, -1, 0, 1]]
        ));
        assert!(!tangent_planes_coincide(&e, &a, &b));
    }

    #[test]
    fn zero_first_derivative_retains_the_wall_limiting_plane() {
        let mut wall = pole_face(vec![], vec![], true);
        wall.degrees = [1, 2];
        wall.controls = vec![
            [0, 0, 0, 1],
            [0, 0, 1, 1],
            [0, 0, 2, 2],
            [1, 0, 0, 1],
            [1, 0, 1, 1],
            [2, 0, 2, 2],
        ];
        for forward in [true, false] {
            let boundary = face_row(&wall, 2, forward, 0);
            let cap: Vec<_> = boundary.iter().map(|&[x, _, z, w]| [x, w, z, w]).collect();
            let limit = limiting_row(&wall, 2, forward).unwrap();
            assert!(tangent_planes_coincide(
                &boundary,
                &cap,
                &adjacent(&wall, 2, forward)
            ));
            assert!(!tangent_planes_coincide(&boundary, &cap, &limit));
            assert!(tangent_planes_coincide(&boundary, &limit, &limit));
        }
    }

    #[test]
    fn crease_plan_preserves_tensor_side_slots_when_a_pole_coedge_is_omitted() {
        let vertices = vec![[0, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1]];
        let line = |a: usize, b: usize| ShellEdge {
            vertices: [a, b],
            controls: vec![
                vertices[a].map(|value| i64::try_from(value).unwrap()),
                vertices[b].map(|value| i64::try_from(value).unwrap()),
            ],
        };
        let edges = vec![line(0, 2), line(2, 1), line(1, 0)];
        let shell = BoundaryShell {
            vertices,
            edges,
            faces: vec![
                pole_face(vec![(0, true), (1, true), (2, true)], vec![1, 2, 3], true),
                pole_face(
                    vec![(2, false), (1, false), (0, false)],
                    vec![3, 2, 1],
                    false,
                ),
            ],
            exterior_count: 1,
            components: vec![vec![0, 1]],
        };
        assert!(crease_plan(&shell).is_ok());
    }
}
