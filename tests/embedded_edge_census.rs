use num_rational::BigRational as Q;
use num_traits::Zero;
use solidcraft_trivariate::{embedded_edge_census::census, interchange, json::Json};
use std::collections::{BTreeMap, BTreeSet};

#[path = "references/embedded_edge_corpus.rs"]
mod corpus;

fn cartesian(point: &Json) -> [Q; 3] {
    let h = point.items().unwrap();
    std::array::from_fn(|i| {
        Q::new(
            h[i].number::<i128>().unwrap().into(),
            h[3].number::<i128>().unwrap().into(),
        )
    })
}

fn contains_midpoint(controls: &[[Q; 3]], point: &[Q; 3]) -> bool {
    let a = &controls[0];
    let b = controls.last().unwrap();
    let Some(axis) = (0..3).find(|i| a[*i] != b[*i]) else {
        return false;
    };
    let d: [Q; 3] = std::array::from_fn(|i| &b[i] - &a[i]);
    let t = (&point[axis] - &a[axis]) / &d[axis];
    if t <= Q::zero() || t >= Q::from_integer(1.into()) {
        return false;
    }
    if (0..3).any(|i| &a[i] + &t * &d[i] != point[i]) {
        return false;
    }
    controls.iter().all(|p| {
        let u = (&p[axis] - &a[axis]) / &d[axis];
        (0..3).all(|i| &a[i] + &u * &d[i] == p[i])
    })
}

/// Independent physical midpoint incidence: no canonical curve, native
/// incidence or shell adjacency helper participates in this count.
fn independent_straight_owners(model: &Json, midpoint: &[Q; 3]) -> BTreeSet<String> {
    let mut owners = BTreeSet::new();
    for block in model.field("blocks").unwrap().items().unwrap() {
        let degree = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|n| n.number::<usize>().unwrap())
            .collect::<Vec<_>>();
        let controls = block.field("controls").unwrap().items().unwrap();
        for axis in 0..3 {
            let fixed = (0..3).filter(|i| *i != axis).collect::<Vec<_>>();
            for first in [0, degree[fixed[0]]] {
                for second in [0, degree[fixed[1]]] {
                    let line = (0..=degree[axis])
                        .map(|at| {
                            let mut i = [0; 3];
                            i[axis] = at;
                            i[fixed[0]] = first;
                            i[fixed[1]] = second;
                            cartesian(
                                &controls[(i[0] * (degree[1] + 1) + i[1]) * (degree[2] + 1) + i[2]],
                            )
                        })
                        .collect::<Vec<_>>();
                    if contains_midpoint(&line, midpoint) {
                        owners.insert(block.field("id").unwrap().text().unwrap().to_owned());
                    }
                }
            }
        }
    }
    owners
}

fn check_vertical_incidences(model: &Json, report: &Json) -> BTreeMap<usize, usize> {
    let mut q_counts = BTreeMap::new();
    for chain in report.field("chains").unwrap().items().unwrap() {
        if chain.field("class").unwrap().text().unwrap() != "V" {
            continue;
        }
        for segment in chain.field("segments").unwrap().items().unwrap() {
            assert_eq!(segment.field("curve").unwrap().text().unwrap(), "straight");
            let ends = segment
                .field("endpoints_homogeneous")
                .unwrap()
                .items()
                .unwrap();
            let a = cartesian(&ends[0]);
            let b = cartesian(&ends[1]);
            let middle = std::array::from_fn(|i| (&a[i] + &b[i]) / Q::from_integer(2.into()));
            let actual = independent_straight_owners(model, &middle);
            let declared = segment
                .field("incident_cells")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|owner| owner.field("block").unwrap().text().unwrap().to_owned())
                .collect();
            assert_eq!(actual, declared);
            let q = segment.field("q").unwrap().number::<usize>().unwrap();
            assert_eq!(actual.len(), q);
            *q_counts.entry(q).or_default() += 1;
        }
    }
    q_counts
}

fn invariant_summary(report: &Json) -> Vec<Json> {
    [
        "cell_count",
        "design_chain_count",
        "segment_count",
        "q_by_segment",
        "class_role_shape_turn_q",
        "vertical_corner_patterns",
    ]
    .into_iter()
    .map(|name| report.field(name).unwrap().clone())
    .collect()
}

#[test]
fn fifty_existing_sources_have_independent_cell_valence_and_pose_invariance() {
    let mut totals = BTreeMap::new();
    let cases = corpus::multiblock();
    assert_eq!(cases.len(), 50);
    for (name, base, placed) in cases {
        eprintln!("census invariant: {name}");
        let base = census(&interchange::build(&base).unwrap()).unwrap();
        let model = interchange::build(&placed).unwrap();
        let before = model.clone();
        let report = census(&model).unwrap();
        assert_eq!(
            invariant_summary(&base),
            invariant_summary(&report),
            "{name}"
        );
        assert_eq!(model, before, "inventory must not mutate its source");
        for (q, count) in check_vertical_incidences(&model, &report) {
            *totals.entry(q).or_insert(0) += count;
        }
    }
    assert_eq!(
        totals,
        BTreeMap::from([(1, 12), (2, 95), (3, 74), (4, 18), (5, 1)])
    );
}

#[test]
fn named_holes_pockets_and_nurbs_remain_semantic_under_rigid_placements() {
    for (name, recipe) in corpus::named() {
        eprintln!("census named: {name}");
        let model = interchange::build(&recipe).unwrap();
        let reference = census(&model).unwrap();
        check_vertical_incidences(&model, &reference);
        for rotation in 0..6 {
            let placed = corpus::placed(recipe.clone(), rotation, 2, [-7, 11, 5]);
            let report = census(&interchange::build(&placed).unwrap()).unwrap();
            assert_eq!(
                invariant_summary(&reference),
                invariant_summary(&report),
                "{name}, rotation {rotation}"
            );
        }
    }
}

#[test]
fn missing_lineage_and_invalid_geometry_are_explicit_atomic_refusals() {
    let source = corpus::polygon("atomic", &[[0, 0], [12, 0], [12, 8], [0, 8]]);
    let model = interchange::build(&source).unwrap();
    let mut no_lineage = model.clone();
    let Json::Object(fields) = &mut no_lineage else {
        unreachable!()
    };
    let Json::Array(faces) = fields.get_mut("design_faces").unwrap() else {
        unreachable!()
    };
    for face in faces {
        let Json::Object(fields) = face else {
            unreachable!()
        };
        fields.remove("lineage");
    }
    let before = no_lineage.clone();
    assert!(census(&no_lineage).is_err());
    assert_eq!(no_lineage, before);

    let mut forged = model;
    let Json::Object(fields) = &mut forged else {
        unreachable!()
    };
    let Json::Array(blocks) = fields.get_mut("blocks").unwrap() else {
        unreachable!()
    };
    let Json::Object(first) = &mut blocks[0] else {
        unreachable!()
    };
    let Json::Array(controls) = first.get_mut("controls").unwrap() else {
        unreachable!()
    };
    let Json::Array(point) = &mut controls[0] else {
        unreachable!()
    };
    point[3] = Json::Number("0".into());
    let before = forged.clone();
    assert!(census(&forged).is_err());
    assert_eq!(forged, before);
}
