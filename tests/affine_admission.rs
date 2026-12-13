use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    exact::bezier::evaluate_tensor,
    nurbs_body::{map_class::MapClass, NurbsBody},
    section_patches::{self, edit_cap, NativeCapSelection, NativeFeature},
};
use std::collections::BTreeMap;
#[path = "references/affine_net.rs"]
mod affine_net;
#[path = "references/edge_generality_corpus.rs"]
mod corpus;

fn independent(d: [usize; 3], net: &[[i64; 4]], axis: usize, j: usize, c: usize) {
    let n = d.map(|p| p + 1);
    let stride = [n[1] * n[2], n[2], 1][axis];
    let start = j - (j / stride % n[axis]) * stride;
    let line: Vec<_> = (0..=d[axis])
        .map(|i| [Q::from_integer(net[start + i * stride][c].into())])
        .collect();
    let zero = Q::from_integer(0.into());
    let samples: Vec<_> = (0..=d[axis])
        .map(|i| {
            let t = Q::new(i.into(), d[axis].into());
            evaluate_tensor([d[axis], 0, 0], &line, &[t, zero.clone(), zero.clone()])
                .unwrap()
                .0[0]
                .clone()
        })
        .collect();
    let three = Q::from_integer(3.into());
    assert!(samples
        .windows(4)
        .any(|s| &s[3] - &s[0] != &three * (&s[2] - &s[1])));
}

#[derive(Default, Debug)]
struct Counts {
    bodies: usize,
    blocked: usize,
    // [all cells, cells failing local affine inclusion]
    classes: BTreeMap<&'static str, [usize; 2]>,
}

fn inspect(name: &str, b: &NurbsBody, counts: &mut Counts) {
    let before = b.to_json();
    let mut blocked = false;
    counts.bodies += 1;
    let spans = b.certified_spans(200_000).unwrap();
    assert!(!spans.is_empty());
    for cell in spans {
        let key = match cell.class {
            MapClass::Regular => "regular",
            MapClass::SimpleEdges(_) => "edge",
            MapClass::SimpleVertex(_) => "vertex",
            MapClass::SimplePole(_) => "simple pole",
            MapClass::QuadraticPole(_) => "quadratic pole",
            MapClass::Sectors { .. } => "sectors",
        };
        let row = counts.classes.entry(key).or_default();
        row[0] += 1;
        let block = cell.source.block;
        if let Some((a, j, c, delta)) = affine_net::obstruction(block.degrees, &block.controls) {
            row[1] += 1;
            if !blocked {
                if j == 0 && a == 2 {
                    println!("boundary line {:?}", &block.controls[..=block.degrees[2]]);
                }
                independent(block.degrees, &block.controls, a, j, c);
                println!(
                    "{name} {} {key} {:?} axis={a} offset={j} component={c} delta={delta}",
                    cell.source.parent_id, block.degrees
                );
                counts.blocked += 1;
                blocked = true;
            }
        }
    }
    assert_eq!(b.to_json(), before);
}

#[test]
fn native_affine_gate() {
    for (file, expected) in [
        ("tests/regressions/pocket_source_domain/regular.json", None),
        (
            "tests/regressions/pocket_source_domain/compact.json",
            Some((9, 0)),
        ),
        (
            "docs/reviews/compact-pocket-fillet-rails/native-feature.json",
            Some((13, 4)),
        ),
    ] {
        let json =
            solidcraft_trivariate::json::parse(&std::fs::read_to_string(file).unwrap()).unwrap();
        let body = NativeFeature::from_json(&json)
            .unwrap()
            .definition_body()
            .unwrap();
        let mut counts = Counts::default();
        if expected.is_none() {
            // Frozen failed gate. Check the original nets separately from certification.
            let before = body.to_json();
            let result = body.certified_spans(200_000);
            if let Err(e) = result {
                assert_eq!(e, "sector proof requires nonnegative coefficients");
                println!("{file} refusal: {e}");
            } else {
                inspect(file, &body, &mut counts);
                assert_eq!(counts.blocked, 0);
            }
            assert_eq!(body.to_json(), before);
            for parent in &body.parents {
                for span in parent.extract_bezier().unwrap() {
                    let block = span.block;
                    assert_eq!(
                        affine_net::obstruction(block.degrees, &block.controls),
                        None
                    );
                }
            }
            continue;
        }
        inspect(file, &body, &mut counts);
        let totals = counts
            .classes
            .values()
            .fold((0, 0), |(n, k), r| (n + r[0], k + r[1]));
        assert_eq!(Some(totals), expected);
        println!("{file} {counts:?}");
    }
}

#[test]
#[ignore = "Frozen 42-target direct edit sweep"]
fn held_out_fillets() {
    let mut counts = Counts::default();
    let mut refused = 0;
    for case in 0..24 {
        let spec = corpus::spec(case, 0x6e0d_2026_1204);
        let b = section_patches::native_body_rings(&corpus::recipe(&spec)).unwrap();
        for target in 0..=usize::from(!spec.holes.is_empty()) {
            let op = if target == 0 {
                format!("{}-op", spec.id)
            } else {
                "hole0-op".to_string()
            };
            let wall_feature = b
                .boundary_regions
                .iter()
                .find(|r| {
                    r.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some(op.as_str())
                })
                .unwrap()
                .feature
                .clone();
            let before = b.to_json();
            match edit_cap(
                &b,
                &NativeCapSelection {
                    wall_feature,
                    upper: true,
                },
                EdgeOperation::Fillet {
                    radius_mm: RationalMeasure {
                        numerator: 1,
                        denominator: 2,
                    },
                },
            ) {
                Ok(edit) => inspect(&format!("{case}/{target}"), &edit.body, &mut counts),
                Err(e) => {
                    refused += 1;
                    println!("{case}/{target} CAD refusal {e}");
                }
            }
            assert_eq!(b.to_json(), before);
        }
    }
    assert_eq!(counts.bodies + refused, 42);
    assert_eq!((counts.bodies, counts.blocked, refused), (36, 36, 6));
    println!("held out {counts:?} refused={refused}");
}

#[test]
fn fillet_affine_displacement_counterexample() {
    // Impose u_z = z on the first axial boundary line of the cap.
    let json = solidcraft_trivariate::json::parse(include_str!(
        "../docs/reviews/compact-pocket-fillet-rails/native-feature.json"
    ))
    .unwrap();
    let b = NativeFeature::from_json(&json)
        .unwrap()
        .definition_body()
        .unwrap();
    let span = b
        .certified_spans(200_000)
        .unwrap()
        .into_iter()
        .find(|s| {
            s.source.parent_id == "patch0_layer0.pocket-a.s0"
                && s.source.block.degrees == [4, 2, 3]
                && s.source.block.controls[0][2] == 9450
        })
        .expect("recorded cubic line");
    let line: Vec<_> = span.source.block.controls[..4]
        .iter()
        .map(|v| v.map(|x| Q::from_integer(x.into())))
        .collect();
    let q = |a: i64, b: i64| Q::new(a.into(), b.into());
    let at = |i| {
        evaluate_tensor([3, 0, 0], &line, &[q(i, 4), q(0, 1), q(0, 1)])
            .unwrap()
            .0
    };
    let [_, _, z, w] = at(1);
    // Quadratic nodal interpolation of W*u_z at 0, 1/2, 1 evaluated at 1/4.
    let field = (&at(0)[2] * q(3, 8) + &at(2)[2] * q(3, 4) - &at(4)[2] * q(1, 8)) / &w;
    assert_eq!(&z / &w, q(253, 32));
    assert_eq!(field - z / w, q(-3, 544));
}
