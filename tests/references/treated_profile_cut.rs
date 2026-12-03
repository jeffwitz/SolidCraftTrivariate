use super::*;
use solidcraft_trivariate::face_profile_extrusion::{
    cut_treated_rectangular_stock, FaceProfileExtrusion,
};

fn profile(bounds: [[f64; 2]; 2], depth: f64) -> FaceProfileExtrusion {
    // One closed periodic polynomial spline in four cubic spans; its area
    // from 1/2 ∮(x dy − y dx) is 403/5 before translation.
    let center = bounds.map(|[a, b]| (a + b) / 2.);
    let mut quarter = [[5., 0.], [5., 3.], [3., 5.], [0., 5.]];
    let mut spans = Vec::new();
    for _ in 0..4 {
        spans.push(
            quarter
                .map(|[x, y]| [x + center[0], y + center[1], 1.])
                .to_vec(),
        );
        quarter = quarter.map(|[x, y]| [-y, x]);
    }
    FaceProfileExtrusion {
        operation: "cut".into(),
        spans,
        bounds,
        thickness: depth,
        depth: 2. * depth,
        frame: [[0., 0., depth], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        tolerance: 1e-6,
    }
}

#[test]
fn through_spline_preserves_treated_stock_and_its_lineage() {
    for (x, y, w, h, depth) in [(0, 0, 40, 40, 12), (3, -5, 30, 44, 16)] {
        let baseline = model(x, y, w, h, depth);
        let mut req = request(baseline);
        req.selection.target = SelectionTarget::Face {
            design_face: design_face_name("stock-op", "cap_end", None),
        };
        req.operation = EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 2,
                denominator: 1,
            },
        };
        let EdgeTreatmentOutcome::Accepted { model: rounded, .. } = treat_edges(req) else {
            panic!("expected rounded source")
        };
        let r = profile(
            [[x as f64, (x + w) as f64], [y as f64, (y + h) as f64]],
            f64::from(depth),
        );
        let ids = vec!["spline-id".to_owned(); r.spans.len()];
        let cut = cut_treated_rectangular_stock(&rounded, &r, "cut-1", &ids).unwrap();
        let delta =
            integrated_volume(&decoded_blocks(&rounded)) - integrated_volume(&decoded_blocks(&cut));
        assert!((delta - depth as f64 * (403. / 5.)).abs() < 2e-7, "{delta}");
        let lineages = |m: &Json| {
            m.field("design_faces")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|r| r.field("lineage").unwrap().to_string())
                .collect::<std::collections::BTreeSet<_>>()
        };
        let mut added = lineages(&cut);
        for key in lineages(&rounded) {
            assert!(added.remove(&key))
        }
        assert_eq!(added.len(), 1);
        let new = added.iter().next().unwrap();
        assert!(new.contains("spline-id") && new.contains("through_wall") && new.contains("cut-1"));
        assert_eq!(
            cut_treated_rectangular_stock(&rounded, &r, "cut-1", &ids).unwrap(),
            cut
        );
        let mut shallow = r.clone();
        shallow.depth = r.thickness / 2.;
        assert_eq!(
            cut_treated_rectangular_stock(&rounded, &shallow, "cut-1", &ids),
            Err("profile_cut_requires_through_depth")
        );
        let mut collision = r.clone();
        let shift = (w as f64 / 2.) - 5. - 1.;
        for c in collision.spans.iter_mut().flatten() {
            c[0] -= shift * c[2]
        }
        assert_eq!(
            cut_treated_rectangular_stock(&rounded, &collision, "cut-1", &ids),
            Err("profile_cut_interacts_with_treated_rim")
        );
    }
}
