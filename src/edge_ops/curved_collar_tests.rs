use super::*;
use crate::{
    edge_ops::local_edge_span::selection::{resolve_design_chain_spans, DesignChainSelection},
    json::{self, Json},
    sketch_arrangement::{LineageKey, LineageRole},
};

fn source() -> (Vec<BracketBlock>, ResolvedDesignChain) {
    let recipe = json::parse(include_str!(
        "../../tests/references/nurbs_profile_lineage_v2.recipe.json"
    ))
    .unwrap();
    let model = crate::interchange::build(&recipe).unwrap();
    let blocks = crate::bracket_json::decode_blocks(&model).unwrap();
    let shell = crate::boundary_shell::boundary_shell(&model).unwrap();
    let rows = model.field("design_faces").unwrap().items().unwrap();
    let mut keys = BTreeMap::new();
    let mut lineage = Vec::new();
    for row in rows {
        let name = row.field("side").unwrap().text().unwrap().as_bytes();
        let side = BlockSide {
            block: row.field("block").unwrap().text().unwrap().into(),
            axis: match name[0] {
                b'u' => 0,
                b'v' => 1,
                _ => 2,
            },
            upper: name[1] == b'1',
        };
        let record = row.field("lineage").unwrap();
        let role_name = record.field("role").unwrap().text().unwrap();
        let role = match role_name {
            "cap_start" => LineageRole::CapStart,
            "cap_end" => LineageRole::CapEnd,
            "lateral" => LineageRole::Lateral,
            _ => panic!("unexpected source fixture role"),
        };
        let entity = match record.field("sketch_entity_id") {
            Ok(Json::String(value)) => Some(value.clone()),
            _ => None,
        };
        let key = LineageKey {
            operation_id: record.field("operation_id").unwrap().text().unwrap().into(),
            role,
            sketch_entity_id: entity,
        };
        keys.insert(role_name.to_owned(), key.clone());
        lineage.push((side, key));
    }
    let selection =
        DesignChainSelection::new(keys["cap_end"].clone(), keys["lateral"].clone()).unwrap();
    let chain = resolve_design_chain_spans(&blocks, &shell, &lineage, &selection).unwrap();
    (blocks, chain)
}

fn refined_source() -> (Vec<BracketBlock>, Vec<BlockEdgeSpan>, usize) {
    let (blocks, chain) = source();
    let columns = detect_columns(&blocks, &chain).unwrap();
    assert_eq!(columns.len(), chain.segments.len());
    assert!(columns.len() > 1);
    assert!(columns.iter().all(|c| c.layers.len() == 1));
    let cuts = columns
        .iter()
        .map(|column| crate::mapped_cut_propagation::CutRequest {
            block: column.layers[0].source,
            axis: column.layers[0].axial_axis,
            parameter: crate::mapped_cut_propagation::CutParameter::new(1, 2).unwrap(),
            provenance: "test-layer-refinement".into(),
        })
        .collect::<Vec<_>>();
    let plan = crate::local_edge_span_propagation::close_local_edge_span(&blocks, &cuts, 1000)
        .unwrap()
        .propagation;
    let mut spans = Vec::new();
    for segment in &chain.segments {
        let span = &segment.block_spans[0];
        let source = blocks.iter().position(|b| b.id == span.block).unwrap();
        for boundary in plan
            .boundary_children
            .iter()
            .filter(|b| b.source_block == source && b.axis == 2 && b.upper)
        {
            let mut child = span.clone();
            child.block = plan.blocks[boundary.child_block].id.clone();
            for side in &mut child.fixed_sides {
                side.block = child.block.clone();
            }
            spans.push(child);
        }
    }
    (plan.blocks, spans, columns.len())
}

#[test]
fn detects_complete_curved_collar_and_transported_axial_stack() {
    let (blocks, spans, count) = refined_source();
    let refined = detect_span_columns(&blocks, &spans).unwrap();
    assert_eq!(refined.len(), count);
    assert!(refined.iter().all(|column| column.layers.len() == 2));
}

#[test]
fn refuses_open_selection_and_nontranslational_curved_collar() {
    let (mut blocks, mut chain) = source();
    chain.closed = false;
    assert_eq!(
        detect_columns(&blocks, &chain).unwrap_err(),
        CollarRefusal::OpenOrEmptyChain
    );
    chain.closed = true;
    let columns = detect_columns(&blocks, &chain).unwrap();
    let layer = &columns[0].layers[0];
    let b = &mut blocks[layer.source];
    let mut ijk = [0; 3];
    ijk[layer.curve_axis] = 1;
    ijk[layer.radial_axis] = usize::from(layer.wall_upper);
    ijk[layer.axial_axis] = usize::from(layer.cap_upper);
    let control = index(b.degrees, ijk);
    b.controls[control][2] += b.controls[control][3];
    assert_eq!(
        detect_columns(&blocks, &chain).unwrap_err(),
        CollarRefusal::UnsupportedPrism
    );
}

#[test]
fn refuses_missing_sector_even_when_the_chain_is_marked_closed() {
    let (blocks, mut chain) = source();
    chain.segments.remove(0);
    assert_eq!(
        detect_columns(&blocks, &chain).unwrap_err(),
        CollarRefusal::IncompleteClosedCollar
    );
}

#[test]
fn refuses_nonplanar_caps_with_an_otherwise_constant_extrusion() {
    let (mut blocks, chain) = source();
    let columns = detect_columns(&blocks, &chain).unwrap();
    let layer = &columns[0].layers[0];
    let b = &mut blocks[layer.source];
    let mut ijk = [0; 3];
    ijk[layer.curve_axis] = 1;
    ijk[layer.radial_axis] = usize::from(layer.wall_upper);
    for z in 0..=1 {
        ijk[layer.axial_axis] = z;
        let control = index(b.degrees, ijk);
        b.controls[control][2] += b.controls[control][3];
    }
    assert_eq!(
        detect_columns(&blocks, &chain).unwrap_err(),
        CollarRefusal::UnsupportedPrism
    );
}

#[test]
fn refuses_a_gap_in_the_supporting_axial_layer() {
    let (mut blocks, spans, _) = refined_source();
    let columns = detect_span_columns(&blocks, &spans).unwrap();
    blocks.remove(columns[0].layers[1].source);
    assert_eq!(
        detect_span_columns(&blocks, &spans).unwrap_err(),
        CollarRefusal::IncompleteClosedCollar
    );
}

#[test]
fn refuses_offset_beyond_the_back_trace_instead_of_reversing_the_residual() {
    let (blocks, chain) = source();
    let result = super::super::curved_collar_assembly::assemble_closed_collar(
        &blocks,
        &chain,
        &Q::new(7.into(), 8.into()),
        true,
        &Q::new(1.into(), 1000.into()),
        "oversized-curved-treatment",
    );
    match result {
        Err(super::super::curved_collar_assembly::CollarAssemblyRefusal::OffsetOutsideCollar) => {}
        Err(reason) => panic!("expected a reversed residual refusal, got {reason:?}"),
        Ok(_) => {
            panic!("an offset outside the collar must never be accepted by flipping its chart")
        }
    }
}
