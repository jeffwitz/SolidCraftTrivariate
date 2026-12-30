//! Independent incidence count on the derived, whole-face analysis view.
//! Usage: audit_column_faces body.json [cell_budget]
//! The compact body stays untouched. This does not measure stress or certify
//! global injectivity, and the corner indices are not FEM approximation nodes.
use solidcraft_trivariate::{edge_layers::FaceIncidence, json::parse, nurbs_body::WideNurbsBody};
use std::collections::BTreeMap;

fn audit(view: &FaceIncidence) -> Result<usize, &'static str> {
    let mut faces = BTreeMap::<_, Vec<_>>::new();
    for cell in &view.cells {
        // Binary ijk convention. Outward cycles on the reference cube.
        for side in [
            [0, 4, 6, 2],
            [1, 3, 7, 5],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 2, 3, 1],
            [4, 5, 7, 6],
        ] {
            let mut ring = side.map(|i| cell[i]);
            let mut key = ring;
            key.sort();
            if key.windows(2).any(|s| s[0] == s[1]) {
                return Err("repeated face vertex");
            }
            let origin = ring.iter().position(|&i| i == key[0]).unwrap();
            ring.rotate_left(origin);
            faces.entry(key).or_default().push(ring);
        }
    }
    let mut pairs = 0;
    for (key, cycles) in faces {
        match (cycles.as_slice(), view.regions.contains_key(&key)) {
            ([_], true) => (),
            ([a, b], false) if *a == [b[0], b[3], b[2], b[1]] => pairs += 1,
            _ => return Err("unmatched or unoriented whole face"),
        }
    }
    if 2 * pairs + view.regions.len() != 6 * view.cells.len() {
        return Err("missing exterior face");
    }
    Ok(pairs)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let source = std::fs::read_to_string(args.next().ok_or("missing native body")?)?;
    let limit = args
        .next()
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(4096);
    if args.next().is_some() {
        return Err("unexpected option".into());
    }
    let body = WideNurbsBody::from_json(&parse(&source)?)?;
    let report = body.validate_structure()?;
    body.validate_interface_orientation()?;
    let view = FaceIncidence::from_body(&body, limit)?;
    let pairs = audit(&view)?;
    println!(
        r#"{{"trace_cells":{},"cells":{},"vertices":{},"paired_faces":{},"exterior_faces":{}}}"#,
        report.compared_interface_cells,
        view.cells.len(),
        view.points.len(),
        pairs,
        view.regions.len()
    );
    Ok(())
}
