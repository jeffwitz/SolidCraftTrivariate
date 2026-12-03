//! Time one public edit on an exported prepared native operand.
//! Run without arguments for the stored adjacent-chamfer regression, or pass
//! an exported operand path followed by its two encoded design face names.
//! Fixture preparation is outside the timings.
#[allow(dead_code)]
#[path = "lateral_spline_cut_probe.rs"]
mod captured;
use solidcraft_trivariate::{
    edge_ops::*,
    embedded_edge_edit::{audit_operand, AuthenticatedEdgeSession, HostProjection},
    json::parse,
};
use std::time::Instant;

fn timed<T>(label: &str, f: impl FnOnce() -> T) -> T {
    let t = Instant::now();
    let result = f();
    println!("{label} {:.6} s", t.elapsed().as_secs_f64());
    result
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (operand, adjacent_design_faces) = match args.as_slice() {
        [] => (
            captured::stock_with_edits(3),
            [
                request::design_face_name("stock-op", "cap_start", None),
                request::design_face_name("stock-op", "lateral", Some("outer-1")),
            ],
        ),
        [path, a, b] => (
            parse(&std::fs::read_to_string(path).unwrap()).unwrap(),
            [a.clone(), b.clone()],
        ),
        _ => {
            panic!("supply an operand JSON path and two encoded design face names, or no arguments")
        }
    };
    let size = RationalMeasure {
        numerator: 1,
        denominator: 1,
    };
    let request = EdgeTreatmentRequest {
        operand,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces,
                piece_index: 0,
            },
            include_tangent_chain: Some(false),
        },
        operation: EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    let sharp = timed("canonical source audit", || {
        solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(
            request.operand.field("source_model").unwrap(),
        )
        .unwrap()
    });
    let mut selection = request.clone();
    selection.operand = sharp;
    timed("sharp reference selection", || {
        request::classify_request(&selection).unwrap()
    });
    timed("independent input replay", || {
        audit_operand(&request.operand).unwrap()
    });
    let result = timed("public treat_edges", || treat_edges(request.clone()));
    let EdgeTreatmentOutcome::Accepted { model, .. } = result else {
        panic!("request refused")
    };
    let verified = timed("independent result replay", || {
        audit_operand(&model).unwrap()
    });
    timed("audited body STEP export", || {
        verified.export_step().unwrap()
    });
    let projection = timed("host projection including replay", || {
        HostProjection::from_operand(&model).unwrap()
    });
    timed("projected STEP export", || {
        projection.export_step().unwrap()
    });
    let complete = Instant::now();
    let session = timed("session input replay", || {
        AuthenticatedEdgeSession::authenticate(request.operand.clone()).unwrap()
    });
    timed("session input projection and export", || {
        session.projection().unwrap().export_step().unwrap()
    });
    let (next, _, projection) = timed("session construct, certify and project", || {
        session.apply(request).unwrap().into_parts()
    });
    timed("session output export", || {
        projection.export_step().unwrap()
    });
    assert_eq!(next, model);
    println!("session total {:.6} s", complete.elapsed().as_secs_f64());
}
