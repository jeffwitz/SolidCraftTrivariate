#[allow(dead_code)]
#[path = "support/generated_spline_stock.rs"]
mod generated;
use generated::{cap, edge, lip, mm, request};
use solidcraft_trivariate::edge_ops::*;
#[test]
fn positive_nonuniform_spline_weights_reach_the_public_operator() {
    for seed in 0..3 {
        let source = generated::stock(seed, true).expect("rational through cut");
        let result = treat_edges(request(
            &source,
            edge(cap("cap_end"), lip()),
            EdgeOperation::Fillet {
                radius_mm: mm(1, 4),
            },
        ));
        match result {
            EdgeTreatmentOutcome::Accepted { model, .. } => {
                solidcraft_trivariate::embedded_edge_edit::audit_operand(&model).unwrap();
            }
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                panic!("rational seed {seed}: {code:?}: {}", details.explanation)
            }
        }
    }
}
