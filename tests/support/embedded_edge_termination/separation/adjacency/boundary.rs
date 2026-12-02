use super::*;

pub(super) fn assert_exterior_boundary_cycle(
    cells: &[CellMotion],
    shared_sides: &[Vec<CellSide>],
) -> BTreeSet<Point> {
    let edges = exterior_edges(cells, shared_sides);
    let (graph, vertices) = exterior_graph(&edges);
    assert_connected_cycle(&graph);
    assert_rectangle_perimeter(&edges, &vertices);
    graph.into_keys().collect()
}

fn exterior_edges<'a>(
    cells: &'a [CellMotion],
    shared_sides: &[Vec<CellSide>],
) -> Vec<Vec<&'a MovingControl>> {
    let mut edges = Vec::new();
    for (index, cell) in cells.iter().enumerate() {
        for side in [CellSide::U0, CellSide::U1, CellSide::V0, CellSide::V1] {
            if shared_sides[index].contains(&side) {
                continue;
            }
            let (edge, _) = boundary_and_inward(cell, side);
            assert!(edge.iter().all(|control| control.before == control.after));
            assert!(monotone_segment(&edge));
            edges.push(edge);
        }
    }
    edges
}

fn exterior_graph<'a>(
    edges: &[Vec<&'a MovingControl>],
) -> (BTreeMap<Point, Vec<Point>>, Vec<Point>) {
    let point = |control: &MovingControl| control.before.clone();
    let mut graph: BTreeMap<Point, Vec<Point>> = BTreeMap::new();
    let mut vertices = Vec::new();
    for edge in edges {
        let a = point(edge[0]);
        let b = point(edge[edge.len() - 1]);
        assert_ne!(a, b, "exterior boundary contains a zero-length edge");
        graph.entry(a.clone()).or_default().push(b.clone());
        graph.entry(b.clone()).or_default().push(a.clone());
        vertices.extend([a, b]);
    }
    (graph, vertices)
}

fn assert_connected_cycle(graph: &BTreeMap<Point, Vec<Point>>) {
    assert!(!graph.is_empty());
    assert!(graph.values().all(|neighbors| neighbors.len() == 2));
    let mut visited = BTreeSet::new();
    let mut stack = vec![graph.keys().next().unwrap().clone()];
    while let Some(vertex) = stack.pop() {
        if visited.insert(vertex.clone()) {
            stack.extend(graph[&vertex].iter().cloned());
        }
    }
    assert_eq!(
        visited.len(),
        graph.len(),
        "exterior boundary is disconnected"
    );
}

fn assert_rectangle_perimeter(edges: &[Vec<&MovingControl>], vertices: &[Point]) {
    let point = |control: &MovingControl| control.before.clone();
    let min_x = vertices.iter().map(|p| p[0].clone()).min().unwrap();
    let max_x = vertices.iter().map(|p| p[0].clone()).max().unwrap();
    let min_y = vertices.iter().map(|p| p[1].clone()).min().unwrap();
    let max_y = vertices.iter().map(|p| p[1].clone()).max().unwrap();
    assert!(min_x < max_x && min_y < max_y);
    let mut intervals: [Vec<(Q, Q)>; 4] = std::array::from_fn(|_| Vec::new());
    for edge in edges {
        let a = point(edge[0]);
        let b = point(edge[edge.len() - 1]);
        let controls: Vec<_> = edge.iter().map(|control| point(control)).collect();
        let (side, axis) = if controls.iter().all(|p| p[1] == min_y) {
            (0, 0)
        } else if controls.iter().all(|p| p[0] == max_x) {
            (1, 1)
        } else if controls.iter().all(|p| p[1] == max_y) {
            (2, 0)
        } else if controls.iter().all(|p| p[0] == min_x) {
            (3, 1)
        } else {
            panic!("external boundary is not the fixed rectangular perimeter");
        };
        intervals[side].push((
            a[axis].clone().min(b[axis].clone()),
            a[axis].clone().max(b[axis].clone()),
        ));
    }
    let bounds = [
        (&min_x, &max_x),
        (&min_y, &max_y),
        (&min_x, &max_x),
        (&min_y, &max_y),
    ];
    for side in 0..4 {
        intervals[side].sort();
        assert_eq!(intervals[side].first().unwrap().0, *bounds[side].0);
        assert_eq!(intervals[side].last().unwrap().1, *bounds[side].1);
        for pair in intervals[side].windows(2) {
            assert_eq!(
                pair[0].1, pair[1].0,
                "rectangular boundary has a gap or overlap"
            );
        }
    }
}

pub(super) fn assert_vertex_fans(
    cells: &[CellMotion],
    connections: &[(usize, CellSide, usize, CellSide)],
    exterior_vertices: &BTreeSet<Point>,
) -> BTreeSet<(Point, Point)> {
    let key = |control: &MovingControl| (control.before.clone(), control.after.clone());
    let mut incident: BTreeMap<(Point, Point), BTreeSet<usize>> = BTreeMap::new();
    let mut fans: BTreeMap<(Point, Point), BTreeMap<usize, BTreeSet<usize>>> = BTreeMap::new();
    for (index, cell) in cells.iter().enumerate() {
        let p = cell.degree_u;
        for control in [
            &cell.controls[0],
            &cell.controls[1],
            &cell.controls[p * 2],
            &cell.controls[p * 2 + 1],
        ] {
            incident.entry(key(control)).or_default().insert(index);
        }
    }
    for &(first, first_side, second, second_side) in connections {
        let (a, _) = boundary_and_inward(&cells[first], first_side);
        let (b, _) = boundary_and_inward(&cells[second], second_side);
        for endpoint in [a[0], *a.last().unwrap()] {
            let vertex = key(endpoint);
            assert!(b.iter().any(|control| key(control) == vertex));
            fans.entry(vertex.clone())
                .or_default()
                .entry(first)
                .or_default()
                .insert(second);
            fans.entry(vertex)
                .or_default()
                .entry(second)
                .or_default()
                .insert(first);
        }
    }
    for (vertex, incident_cells) in &incident {
        let graph = fans.entry(vertex.clone()).or_default();
        for &cell in incident_cells {
            graph.entry(cell).or_default();
        }
        let mut visited = BTreeSet::new();
        let mut stack = vec![*incident_cells.iter().next().unwrap()];
        while let Some(cell) = stack.pop() {
            if visited.insert(cell) {
                stack.extend(
                    graph
                        .get(&cell)
                        .into_iter()
                        .flat_map(|neighbors| neighbors.iter().copied()),
                );
            }
        }
        assert_eq!(visited, *incident_cells, "vertex fan is disconnected");
        let degrees: Vec<_> = incident_cells
            .iter()
            .map(|cell| graph[cell].len())
            .collect();
        if exterior_vertices.contains(&vertex.0) {
            assert!(degrees.iter().all(|degree| *degree <= 2));
            let ends = degrees.iter().filter(|degree| **degree == 1).count();
            assert!(
                incident_cells.len() == 1 && ends == 0 || ends == 2,
                "boundary fan is not one path"
            );
        } else {
            assert!(
                degrees.iter().all(|degree| *degree == 2),
                "interior fan is not one cycle"
            );
        }
    }
    incident.into_keys().collect()
}
