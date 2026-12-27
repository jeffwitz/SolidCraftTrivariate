//! Read the flat Abaqus subset written by screen.py. No access to parent maps.
//! Compile against the FieldCraft mesh and model libraries.
use fieldcraft_mesh::quality::conformity;
use fieldcraft_model::ElementKind;
use std::fs;

fn main() {
    println!("deck,free_faces,open_edges,coincident_nodes,wrong_midpoints");
    for file in std::env::args_os().skip(1) {
        let path = std::path::Path::new(&file);
        let text = fs::read_to_string(path).unwrap();
        let (nodes, rest) = text
            .strip_prefix("*NODE\n")
            .unwrap()
            .split_once("*ELEMENT, TYPE=C3D")
            .unwrap();
        let (spec, body) = rest.split_once('\n').unwrap();
        let kind = match spec.split(',').next().unwrap() {
            "8" => ElementKind::Hex8,
            "20" => ElementKind::Hex20,
            _ => panic!("unexpected element"),
        };
        let points: Vec<(u32, [f64; 3])> = nodes
            .lines()
            .map(|line| {
                let mut fields = line.split(',').map(str::trim);
                let id = fields.next().unwrap().parse().unwrap();
                let xyz = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
                assert!(fields.next().is_none());
                (id, xyz)
            })
            .collect();
        let ids: Vec<u32> = body
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap())
            .collect();
        let stride = kind.node_count() + 1;
        assert_eq!(ids.len() % stride, 0);
        let faces = conformity(
            &points,
            ids.chunks(stride).map(|row| (row[0], kind, &row[1..])),
            1e-6,
        )
        .unwrap();
        println!(
            "{},{},{},{},{}",
            path.file_name().unwrap().to_str().unwrap(),
            faces.free_faces.len(),
            faces.open_edges.len(),
            faces.coincident.len(),
            faces.midside_mismatches.len()
        );
    }
}
