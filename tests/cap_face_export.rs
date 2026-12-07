//! Split-edge STEP export: one host face per planar cap design feature
//! (parent interfaces are not host edges on a flat cap), closed shell,
//! on corpus bodies, treated bodies and through-cut bodies, in moved poses.

use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::section_patches::{
    self, edit_cap, through_cut, NativeCapSelection, ThroughCut,
};
use std::collections::BTreeMap;

#[path = "references/edge_generality_corpus.rs"]
mod corpus;
#[path = "references/s4_plates.rs"]
mod plates;

const SEED: u64 = 0x6e0d_2026_1204;

/// Independent STEP reading: every face's edge curves (through its loops)
/// and its plane-or-not carrier; every referenced edge curve must be used
/// by exactly two face loops (closed 2-manifold shell). Returns the number
/// of faces.
fn closed_face_count(step: &str) -> usize {
    let mut entities: BTreeMap<u64, String> = BTreeMap::new();
    for line in step.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix('#') {
            if let Some((id, body)) = rest.split_once('=') {
                if let Ok(id) = id.trim().parse::<u64>() {
                    entities.insert(id, body.trim().to_owned());
                }
            }
        }
    }
    let refs = |s: &str| -> Vec<u64> {
        // Names are quoted and may contain '#'.
        let unquoted: String = s.split('\'').step_by(2).collect();
        unquoted
            .split('#')
            .skip(1)
            .filter_map(|x| {
                x.chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect::<String>()
                    .parse()
                    .ok()
            })
            .collect()
    };
    let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
    let mut faces = 0;
    for body in entities.values() {
        if !body.starts_with("ADVANCED_FACE") {
            continue;
        }
        faces += 1;
        let r = refs(body);
        // ADVANCED_FACE('',(bounds),surface,sense): every ref but the last
        // is a bound.
        for bound in &r[..r.len() - 1] {
            let b = &entities[bound];
            let lp = refs(b)[0];
            for oriented in refs(&entities[&lp]) {
                let edge = refs(&entities[&oriented])[0];
                *uses.entry(edge).or_default() += 1;
            }
        }
    }
    assert!(uses.values().all(|&n| n == 2), "open or non-manifold shell");
    faces
}

/// Exported faces per cap feature (from the face-to-region map, which must
/// match the STEP face count).
fn cap_faces(body: &NurbsBody) -> BTreeMap<String, usize> {
    let step = body.export_step_split_edges().unwrap();
    let regions = body.split_edge_face_regions().unwrap();
    assert_eq!(closed_face_count(&step), regions.len());
    assert!(step.len() < 1 << 20);
    let mut out = BTreeMap::new();
    for r in regions {
        let region = &body.boundary_regions[r];
        if region.region.axis == 2 {
            *out.entry(region.feature.clone()).or_default() += 1;
        }
    }
    out
}

/// Every cap feature of a connected plate is one host face.
fn assert_one_face_per_cap(body: &NurbsBody, what: &str) {
    let caps = cap_faces(body);
    assert!(!caps.is_empty(), "{what}: no cap face");
    for (feature, n) in caps {
        assert_eq!(n, 1, "{what}: {feature} written as {n} faces");
    }
}

#[test]
fn corpus_caps_export_as_one_face_each() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let body = section_patches::native_body(&corpus::recipe(&spec)).unwrap();
        assert_one_face_per_cap(&body, &spec.id);
    }
}

fn fillet(n: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: n,
            denominator: 1,
        },
    }
}

/// Treated (native cap fillet on either cap) and through-cut bodies, in
/// quarter-turn, translated and scaled poses.
#[test]
fn treated_and_cut_caps_export_as_one_face_each() {
    use num_rational::BigRational as Q;
    for (k, quarter, t) in [
        (1.0, 0, [0.0, 0.0]),
        (2.0, 1, [7.0, -3.0]),
        (1.0, 3, [-4.0, 5.0]),
    ] {
        let recipe = plates::spline_and_square_plate_posed(k, quarter, t);
        let base = NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json())
            .unwrap();
        assert_one_face_per_cap(&base, "base");
        let (feature, _) = plates::wall_feature(&base, "sk-hole1-op");
        let mut body = base.clone();
        for upper in [true, false] {
            let selection = NativeCapSelection {
                wall_feature: feature.clone(),
                upper,
            };
            body = edit_cap(&body, &selection, fillet(k as i128)).unwrap().body;
            assert_one_face_per_cap(&body, "treated");
        }
        // A through cut in a parent the fillets left untouched: the hole is
        // one more inner loop of the same cap faces.
        let changed: Vec<String> = body
            .parents
            .iter()
            .zip(&base.parents)
            .filter(|(a, b)| a != b)
            .map(|(a, _)| a.id.clone())
            .collect();
        let parent = body
            .parents
            .iter()
            .find(|p| !changed.contains(&p.id))
            .unwrap();
        let e = parent
            .evaluate([
                solidcraft_trivariate::constraint_system::Ratio::new(1, 2).unwrap(),
                solidcraft_trivariate::constraint_system::Ratio::new(1, 2).unwrap(),
                solidcraft_trivariate::constraint_system::Ratio::new(0, 1).unwrap(),
            ])
            .unwrap();
        let cut = ThroughCut {
            contour: "extra".into(),
            operation_id: "extra-op".into(),
            entity: "extra-circle".into(),
            centre: [e.point[0].clone(), e.point[1].clone()],
            radius: Q::new((k as i64).into(), 2.into()),
        };
        let cut = through_cut(&body, &cut).unwrap();
        assert_one_face_per_cap(&cut.body, "cut");
    }
}

