use super::*;
use crate::{
    boundary_shell::shell_from_faces_unclassified,
    bracket_json, incidence,
    json::{object, Json},
};

fn key(role: LineageRole, entity: Option<&str>) -> LineageKey {
    LineageKey {
        operation_id: "extrude-op".into(),
        role,
        sketch_entity_id: entity.map(str::to_owned),
    }
}

fn side_name(side: &BlockSide) -> String {
    format!("{}{}", ["u", "v", "w"][side.axis], u8::from(side.upper))
}

fn lineage_for_old_side(axis: usize, upper: bool) -> LineageKey {
    match (axis, upper) {
        (0, false) => key(LineageRole::CapStart, None),
        (0, true) => key(LineageRole::CapEnd, None),
        (1, false) => key(LineageRole::Lateral, Some("y-low")),
        (1, true) => key(LineageRole::Lateral, Some("y-high")),
        (2, false) => key(LineageRole::Lateral, Some("z-low")),
        _ => key(LineageRole::Lateral, Some("z-high")),
    }
}

fn boxes(count: usize, y_offset: i64, prefix: &str) -> Vec<BracketBlock> {
    (0..count)
        .map(|segment| {
            let x0 = segment as i64;
            let y0 = y_offset;
            let controls = (0..=1)
                .flat_map(|i| {
                    (0..=1).flat_map(move |j| (0..=1).map(move |k| [x0 + i, y0 + j, k, 1]))
                })
                .collect();
            BracketBlock {
                id: format!("{prefix}_{segment}"),
                degrees: [1, 1, 1],
                controls,
            }
        })
        .collect()
}

fn permute_blocks(
    blocks: &[BracketBlock],
    permutation: [usize; 3],
    flips: [bool; 3],
) -> Vec<BracketBlock> {
    blocks
        .iter()
        .map(|block| {
            let degrees = permutation.map(|axis| block.degrees[axis]);
            let mut controls = Vec::with_capacity(block.controls.len());
            for i in 0..=degrees[0] {
                for j in 0..=degrees[1] {
                    for k in 0..=degrees[2] {
                        let new_index = [i, j, k];
                        let mut old_index = [0; 3];
                        for new_axis in 0..3 {
                            let old_axis = permutation[new_axis];
                            old_index[old_axis] = if flips[new_axis] {
                                block.degrees[old_axis] - new_index[new_axis]
                            } else {
                                new_index[new_axis]
                            };
                        }
                        controls.push(block.controls[control_index(block.degrees, old_index)]);
                    }
                }
            }
            BracketBlock {
                id: block.id.clone(),
                degrees,
                controls,
            }
        })
        .collect()
}

fn test_model(
    blocks: Vec<BracketBlock>,
    permutation: [usize; 3],
    flips: [bool; 3],
) -> (Json, Vec<(BlockSide, LineageKey)>) {
    let incidence = incidence::enumerate_faces(&blocks).unwrap();
    let mut rows = Vec::new();
    let mut lineage = Vec::new();
    for side in incidence.exterior {
        let old_axis = permutation[side.axis];
        let old_upper = side.upper ^ flips[side.axis];
        let owner = lineage_for_old_side(old_axis, old_upper);
        rows.push(object([
            ("block", Json::String(side.block.clone())),
            ("side", Json::String(side_name(&side))),
            (
                "feature",
                Json::String(format!("{}:{}", owner.operation_id, owner.role.as_str())),
            ),
        ]));
        lineage.push((side, owner));
    }
    let model = object([
        ("blocks", bracket_json::encode_blocks(blocks)),
        ("design_faces", Json::Array(rows)),
    ]);
    (model, lineage)
}

fn shell_for(model: &Json) -> BoundaryShell {
    shell_from_faces_unclassified(
        model,
        &object([("cavities", Json::Number("0".into()))]),
        "edge_request_preflight",
    )
    .unwrap()
}

fn selected_pair() -> DesignChainSelection {
    DesignChainSelection::new(
        key(LineageRole::Lateral, Some("y-low")),
        key(LineageRole::Lateral, Some("z-low")),
    )
    .unwrap()
}

#[test]
fn resolves_three_fragmented_block_edges_from_face_lineage() {
    let blocks = boxes(3, 0, "segment");
    let (model, lineage) = test_model(blocks.clone(), [0, 1, 2], [false; 3]);
    let shell = shell_for(&model);
    let chain = resolve_design_chain_spans(&blocks, &shell, &lineage, &selected_pair()).unwrap();
    assert!(!chain.closed);
    assert_eq!(chain.segments.len(), 3);
    assert_eq!(
        chain
            .segments
            .iter()
            .map(|s| s.block_spans.len())
            .collect::<Vec<_>>(),
        [1, 1, 1]
    );
    for pair in chain.segments.windows(2) {
        assert_eq!(pair[0].to_vertex, pair[1].from_vertex);
    }
    assert!(chain
        .segments
        .iter()
        .all(|s| s.block_spans[0].parameter_axis == 0));
}

#[test]
fn resolves_after_every_axis_permutation_and_parameter_flip() {
    let base = boxes(3, 0, "segment");
    for permutation in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for mask in 0..8 {
            let flips = [mask & 1 != 0, mask & 2 != 0, mask & 4 != 0];
            let blocks = permute_blocks(&base, permutation, flips);
            let (model, lineage) = test_model(blocks.clone(), permutation, flips);
            let shell = shell_for(&model);
            let chain =
                resolve_design_chain_spans(&blocks, &shell, &lineage, &selected_pair()).unwrap();
            let expected_axis = permutation.iter().position(|axis| *axis == 0).unwrap();
            assert_eq!(chain.segments.len(), 3);
            assert!(chain.segments.iter().all(|segment| {
                segment.block_spans.len() == 1
                    && segment.block_spans[0].parameter_axis == expected_axis
            }));
        }
    }
}

#[test]
fn refuses_disconnected_chains_with_same_face_pair() {
    let mut blocks = boxes(3, 0, "first");
    blocks.extend(boxes(3, 3, "second"));
    let (model, lineage) = test_model(blocks.clone(), [0, 1, 2], [false; 3]);
    let shell = shell_for(&model);
    let refusal =
        resolve_design_chain_spans(&blocks, &shell, &lineage, &selected_pair()).unwrap_err();
    assert_eq!(refusal, SelectionRefusal::AmbiguousChain);
    assert!(refusal.explanation().contains("persistent edge lineage"));
}
