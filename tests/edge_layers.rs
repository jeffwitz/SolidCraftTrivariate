use solidcraft_trivariate::{
    edge_layers::{plan, Edge, Joint, SharpView, Turn},
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::collections::BTreeMap;

const BOX: &str = include_str!("regressions/edge_layers/x_bloc_12_aretes_R3.body.json");
const POCKET: &str = include_str!("regressions/edge_layers/usinage_coins_R4_seuls.body.json");
const PAIR: &str = include_str!("regressions/edge_layers/deux_poches_2_profondeurs_R1.body.json");
const BORE: &str = include_str!("regressions/edge_layers/g_trou_bord_R1.body.json");
const STEP: &str = include_str!("regressions/edge_layers/y_marche_aretes_verticales_R3.body.json");

fn body(src: &str) -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(src).unwrap()).unwrap()
}

fn moved(mut b: WideNurbsBody, scale: i128, offset: i128, rotation: usize) -> WideNurbsBody {
    for p in &mut b.parents {
        for q in &mut p.controls {
            q[..3].rotate_left(rotation % 3);
            // Proper rational rotation followed by a uniform scale and translation.
            let [x, y, z, w] = *q;
            *q = [
                scale * (3 * x - 4 * y) + 5 * w * offset,
                scale * (4 * x + 3 * y) - 5 * w * offset,
                5 * scale * z + 10 * w * offset,
                5 * w,
            ];
        }
    }
    b
}

#[test]
fn seeded_edge_sets_match_independent_box_face_count() {
    let original = body(BOX);
    let mut seed = 0x70d69ac4_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        seed >> 32
    };
    let mut admitted = 0;
    for _ in 0..64 {
        let mut b = original.clone();
        let lengths = [next() % 60 + 1, next() % 70 + 1, next() % 80 + 1];
        for q in &mut b.parents[0].controls {
            for i in 0..3 {
                q[i] *= i128::from(lengths[i]);
            }
        }
        let b = moved(
            b,
            i128::from(next() % 8 + 1),
            i128::from(next() % 500) - 240,
            next() as usize,
        );
        let before = b.clone();
        let v = SharpView::from_body(&b, 1).unwrap();
        assert_eq!(v.regions.len(), 6);
        assert!(v.turns.len() == 12 && v.turns.values().all(|t| *t == Turn::Convex));
        let axis = next() as usize % 3;
        let mask = next() % 15 + 1;
        let edges: Vec<_> = v
            .turns
            .keys()
            .filter(|e| e[0] ^ e[1] == 1 << axis)
            .enumerate()
            .filter_map(|(i, e)| (mask >> i & 1 == 1).then_some(*e))
            .collect();
        let mut expected = std::collections::BTreeSet::new();
        for e in &edges {
            for d in 0..3 {
                if d != axis {
                    expected.insert((d, (e[0] >> d) & 1));
                }
            }
        }
        let p = v.plan(&edges).unwrap();
        assert_eq!(p.sheet.len(), expected.len());
        assert_eq!(p.cells.len(), 1 + expected.len());
        assert_eq!(p.joints.len(), edges.len() * 2);
        assert!(p
            .joints
            .values()
            .all(|j| matches!(j, Joint::End { cap_quads: 1 })));
        assert_eq!(before, b);
        admitted += 1;
    }
    assert!(admitted >= 50);
}

#[test]
fn all_box_edges_add_six_faces_and_no_vertex_caps() {
    for b in [body(BOX), moved(body(BOX), 19, -350, 2)] {
        let v = SharpView::from_body(&b, 1).unwrap();
        let p = v
            .plan(&v.turns.keys().copied().collect::<Vec<_>>())
            .unwrap();
        assert_eq!((p.cells.len(), p.copies.len(), p.joints.len()), (7, 8, 8));
        assert!(p.joints.values().all(|j| *j == Joint::Corner));
        assert!(p.sites.values().all(|s| s.land.is_none()));
        let mitre = v.plan(&[[0, 1], [0, 2]]).unwrap();
        assert_eq!(mitre.joints[&0], Joint::Mitre);
        assert_eq!(mitre.sites[&[0, 1]].land, Some([0, 1, 2, 3]));
    }
}

#[test]
fn partial_interfaces_caps_and_cylindrical_seams_keep_their_incidence() {
    for (txt, selection, count) in [
        (PAIR, &[[4, 6]][..], (42, 9)),
        (POCKET, &[[6, 23], [4, 14], [7, 19], [5, 15]][..], (9, 4)),
        (
            BORE,
            &[[25, 39], [19, 25], [13, 19], [13, 39]][..],
            (14, 18),
        ),
    ] {
        let mut reference = None;
        for b in [body(txt), moved(body(txt), 3, -17, 1)] {
            let v = SharpView::from_body(&b, count.0).unwrap();
            let p = v.plan(selection).unwrap();
            assert_eq!(p.cells.len(), count.0 + count.1);
            let internal = p
                .sheet
                .keys()
                .filter(|q| !v.regions.contains_key(*q))
                .count();
            if txt == BORE {
                assert!(p.joints.values().all(|j| *j == Joint::Through));
                assert!(p.sites.values().all(|s| s.land.is_some()));
                assert_eq!(internal, 0);
            } else {
                assert_eq!(internal, count.1);
            }
            let reverse: Vec<Edge> = selection.iter().rev().map(|&[a, b]| [b, a]).collect();
            assert_eq!(v.plan(&reverse).unwrap(), p);
            if let Some(old) = reference.replace(p.clone()) {
                assert_eq!(p, old);
            }
        }
    }
}

#[test]
fn near_misses_do_not_change_the_operand() {
    for b in [body(STEP), moved(body(STEP), 7, 100, 2)] {
        let before = b.clone();
        assert!(SharpView::from_body(&b, 2).is_err());
        let v = SharpView::from_body(&b, 3).unwrap();
        assert!(v.plan(&[[6, 12], [7, 13]]).unwrap_err().contains("runout"));
        assert!(v.plan(&[]).is_err());
        let smooth = *v.turns.iter().find(|(_, t)| **t == Turn::Smooth).unwrap().0;
        assert!(v.plan(&[smooth]).is_err());
        assert!(v.plan(&[[6, 12], [12, 6]]).is_err());
        assert!(plan(&v.cells, &BTreeMap::new(), &[[6, 12]]).is_err());
        assert!(plan(&[v.cells[0]; 3], &v.turns, &[[6, 12]]).is_err());
        assert_eq!(before, b);
    }
}

/// Independent lower bound. Nine edge-disjoint dual paths connect the
/// two forced cap owners to cells on the opposite side of the separation.
/// Every solution under these constraints must cut each path at least once.
#[test]
fn the_two_caps_have_a_minimum_sheet_witness() {
    let v = SharpView::from_body(&body(PAIR), 42).unwrap();
    let plan = v.plan(&[[4, 6]]).unwrap();
    let paths: &[&[usize]] = &[
        &[22, 25],
        &[22, 21],
        &[34, 33],
        &[34, 25],
        &[22, 19, 18, 21],
        &[22, 23, 26, 25],
        &[34, 37, 36, 33],
        &[34, 31, 30, 33],
        &[34, 35, 32, 17, 16, 15, 1, 0],
    ];
    let mut faces = std::collections::BTreeSet::new();
    for path in paths {
        assert!([22, 34].contains(&path[0]));
        assert!([0, 21, 24, 25, 33].contains(path.last().unwrap()));
        let mut cuts = 0;
        for pair in path.windows(2) {
            let mut face: Vec<_> = v.cells[pair[0]]
                .into_iter()
                .filter(|w| v.cells[pair[1]].contains(w))
                .collect();
            face.sort_unstable();
            let q: [usize; 4] = face.try_into().unwrap();
            assert!(faces.insert(q));
            cuts += usize::from(plan.sheet.contains_key(&q));
        }
        assert_eq!(cuts, 1);
    }
    assert_eq!(plan.sheet.len(), paths.len());
}
