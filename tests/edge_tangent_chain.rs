use solidcraft_trivariate::{
    edge_treatment_complex::{
        apply_selected_edit, audited_operand_geometry, export_audited_operand_step,
        export_selected_treatment_step,
    },
    edge_treatment_plan::EdgeSelection,
    json::{object, parse, Json},
};

fn model() -> Json {
    parse(include_str!("references/filleted-bracket.model.json")).unwrap()
}

fn one_top_rail_segment(model: &Json) -> EdgeSelection {
    let shell = solidcraft_trivariate::boundary_shell::boundary_shell(model).unwrap();
    let edge_index = shell
        .edges
        .iter()
        .enumerate()
        .find_map(|(index, edge)| {
            let on_y0_top = edge
                .controls
                .iter()
                .all(|h| h[3] > 0 && h[1] == 0 && i128::from(h[2]) == 40 * i128::from(h[3]));
            let spans_pick = {
                let a = &shell.vertices[edge.vertices[0]];
                let b = &shell.vertices[edge.vertices[1]];
                let lo = a[0] * b[3];
                let hi = b[0] * a[3];
                35 * a[3] * b[3] <= lo.max(hi) && 35 * a[3] * b[3] >= lo.min(hi)
            };
            (on_y0_top && spans_pick).then_some(index)
        })
        .expect("SolidCraft top rail is split through x=35 mm");
    let (face, loop_edge) = shell
        .faces
        .iter()
        .find_map(|face| {
            face.loop_edges
                .iter()
                .position(|edge| edge.0 == edge_index)
                .map(|loop_edge| (face, loop_edge))
        })
        .expect("top rail edge has an exterior face owner");
    EdgeSelection::Edge {
        block: face.block.clone(),
        side: face.side.clone(),
        loop_edge,
    }
}

fn request(selection: EdgeSelection, tangent_chain: bool) -> Json {
    let (block, side, loop_edge) = match selection {
        EdgeSelection::Edge {
            block,
            side,
            loop_edge,
        } => (block, side, loop_edge),
        _ => unreachable!(),
    };
    object([
        (
            "selection",
            object([
                ("kind", Json::String("edge".into())),
                ("block", Json::String(block)),
                ("side", Json::String(side)),
                ("loop_edge", Json::Number(loop_edge.to_string())),
            ]),
        ),
        ("operation", Json::String("chamfer".into())),
        (
            "size_mm",
            Json::Array(vec![Json::Number("7".into()), Json::Number("1".into())]),
        ),
        ("tangent_chain", Json::Bool(tangent_chain)),
    ])
}

fn step_data(step: &str) -> &str {
    let data = step.find("DATA;").expect("STEP has DATA section");
    let end = step[data..]
        .find("ENDSEC;")
        .map(|offset| data + offset + "ENDSEC;".len())
        .expect("STEP DATA section closes");
    &step[data..end]
}

#[test]
fn tangent_chain_continues_only_the_seeded_exterior_rail_and_replays_its_flag() {
    let source = model();
    let selection = one_top_rail_segment(&source);
    let strict = request(selection.clone(), false);
    assert!(export_selected_treatment_step(&source, &strict).is_err());
    let tangent_request = request(selection, true);
    let step = export_selected_treatment_step(&source, &tangent_request).unwrap();
    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    assert!(step.contains("CLOSED_SHELL"));

    let (edited, replayed_step) = apply_selected_edit(&source, &tangent_request).unwrap();
    let audited_step = export_audited_operand_step(&edited).unwrap();
    let geometry = audited_operand_geometry(&edited).unwrap();
    assert_eq!(source.field("blocks").unwrap().items().unwrap().len(), 36);
    // Ten parent volumes receive an inserted axial break and split into two
    // Bézier audit spans each. Their logical volume identities remain intact.
    assert_eq!(geometry.field("blocks").unwrap().items().unwrap().len(), 46);
    assert_eq!(step_data(&audited_step), step_data(&replayed_step));
    assert!(edited
        .field("solidcraft_operand")
        .unwrap()
        .field("operations")
        .unwrap()
        .items()
        .unwrap()[0]
        .field("tangent_chain")
        .unwrap()
        .bool()
        .unwrap());
    assert_eq!(audited_operand_geometry(&source).unwrap(), source);
}
