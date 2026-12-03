#[allow(dead_code)]
#[path = "support/generated_spline_stock.rs"]
mod generated;
#[path = "support/rim_volume.rs"]
mod rim_volume;
use generated::{cap, edge, lip, mm, request};
use solidcraft_trivariate::edge_ops::*;
#[test]
fn positive_nonuniform_spline_weights_reach_the_public_operator() {
    for seed in 0..3 {
        check_seed(seed, true);
    }
}

fn check_seed(seed: u64, fillet: bool) {
    let source = generated::stock(seed, true).expect("rational through cut");
    let length = rim_volume::aperture_length(&source);
    let result = treat_edges(request(
        &source,
        edge(cap(if fillet { "cap_end" } else { "cap_start" }), lip()),
        if fillet {
            EdgeOperation::Fillet {
                radius_mm: mm(1, 4),
            }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: mm(1, 4),
                setback_second_mm: mm(1, 4),
            }
        },
    ));
    match result {
        EdgeTreatmentOutcome::Accepted { model, report } => {
            rim_volume::check(&report, length, 0.25, fillet);
            solidcraft_trivariate::embedded_edge_edit::audit_operand(&model).unwrap();
        }
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("rational seed {seed}: {code:?}: {}", details.explanation)
        }
    }
}

#[test]
#[ignore = "T3: positive-weight piecewise rational profiles with independent handle lengths"]
fn variable_weight_apertures_cover_fifty_generated_profiles() {
    std::thread::scope(|scope| {
        for lane in 0..3 {
            scope.spawn(move || {
                for seed in (lane..50).step_by(3) {
                    check_seed(seed, seed % 2 == 0);
                    eprintln!("qualified weighted aperture seed {seed}");
                }
            });
        }
    });
}
