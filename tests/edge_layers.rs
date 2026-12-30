use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_layers::{fit, plan, Edge, Finish, Joint, SharpView, Turn},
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
        let scale = i128::from(next() % 8 + 1);
        let b = moved(b, scale, i128::from(next() % 500) - 240, next() as usize);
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
        let kind = if admitted % 2 == 0 {
            Finish::Bevel
        } else {
            Finish::Round
        };
        let candidate = fit(
            &b,
            &edges,
            kind,
            Ratio::new(scale, 1).unwrap(),
            p.cells.len(),
        )
        .unwrap();
        assert_eq!(candidate.body.parents.len(), p.cells.len());
        assert_eq!(
            candidate
                .origins
                .iter()
                .filter(|(_, e)| e.is_some())
                .count(),
            2 * edges.len()
        );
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
        assert!(fit(&b, &[[6, 12], [7, 13]], Finish::Round, Ratio::one(), 3).is_err());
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

#[test]
fn the_two_halves_lie_on_the_same_analytic_profile() {
    use num_rational::BigRational;
    let q = |a: i64| BigRational::from_integer(a.into());
    let b = body(BOX);
    for kind in [Finish::Round, Finish::Bevel] {
        let v = fit(&b, &[[6, 4]], kind, Ratio::new(3, 1).unwrap(), 3).unwrap();
        let mut strips = 0;
        for (f, (_, edge)) in v.body.boundary_regions.iter().zip(&v.origins) {
            if edge.is_none() {
                continue;
            }
            assert_eq!(edge, &Some([4, 6]));
            let g = &f.region;
            let p = v.body.parents.iter().find(|p| p.id == g.parent_id).unwrap();
            let tangents = [[1, 2], [0, 2], [0, 1]][g.axis];
            let j = g
                .domain
                .iter()
                .position(|k| k[0] != Ratio::zero() || k[1] != Ratio::one())
                .unwrap();
            for i in 0..=7 {
                let mut t = [Ratio::new(2, 5).unwrap(); 3];
                t[g.axis] = if g.upper { Ratio::one() } else { Ratio::zero() };
                let start = if g.domain[j][0] == Ratio::zero() {
                    0
                } else {
                    14
                };
                t[tangents[j]] = Ratio::new(start + i, 21).unwrap();
                let [_, y, z] = p.evaluate(t).unwrap().point;
                match kind {
                    Finish::Round => assert_eq!((y - q(3)).pow(2) + (z - q(27)).pow(2), q(9)),
                    Finish::Bevel => assert_eq!(y + q(30) - z, q(3)),
                }
            }
            strips += 1;
        }
        assert_eq!(strips, 2);
    }
}

#[test]
fn split_selections_and_finished_insets_keep_their_boundary_origins() {
    let cases: &[(&str, &[Edge], i128, usize)] = &[
        (
            include_str!("regressions/edge_layers/x_equerre_trois_conges.body.json"),
            &[[6, 7], [0, 4], [1, 5]],
            3,
            10,
        ),
        (
            include_str!("regressions/edge_layers/poche_L_R1.body.json"),
            &[
                [4, 6],
                [6, 10],
                [10, 14],
                [14, 15],
                [15, 19],
                [18, 19],
                [11, 18],
                [7, 11],
                [5, 7],
                [4, 5],
            ],
            1,
            36,
        ),
        (
            include_str!("regressions/edge_layers/y_nervure_pied_complet_R1.body.json"),
            &[[7, 22], [7, 11], [11, 18]],
            1,
            38,
        ),
        (POCKET, &[[6, 23], [4, 14], [7, 19], [5, 15]], 4, 13),
        (PAIR, &[[4, 6]], 1, 51),
    ];
    for &(src, edges, r, n) in cases {
        for (b, scale) in [(body(src), 1), (moved(body(src), 7, -100, 1), 7)] {
            let before = b.clone();
            let v = fit(
                &b,
                edges,
                Finish::Round,
                Ratio::new(r * scale, 1).unwrap(),
                n,
            )
            .unwrap();
            assert_eq!(v.body.parents.len(), n);
            let mut ids = std::collections::BTreeSet::new();
            for (&(i, e), region) in v.origins.iter().zip(&v.body.boundary_regions) {
                if let Some(e) = e {
                    ids.insert(e);
                } else {
                    assert_eq!(region.feature, b.boundary_regions[i].feature);
                }
            }
            assert_eq!(ids, edges.iter().copied().collect());
            assert_eq!(b, before);
        }
    }
}

#[test]
fn a_failed_placement_never_returns_a_partial_body() {
    for (b, s) in [(body(BOX), 1), (moved(body(BOX), 5, -14, 2), 5)] {
        let before = b.clone();
        let f = |edges: &[Edge], r: i128, limit| {
            fit(
                &b,
                edges,
                Finish::Round,
                Ratio::new(s * r, 1).unwrap(),
                limit,
            )
        };
        assert!(f(&[[4, 6]], 0, 3).is_err());
        assert!(f(&[[4, 6]], 1, 2).is_err());
        assert!(f(&[[4, 6], [6, 4]], 1, 3).is_err());
        assert!(f(&[[4, 6]], 40, 3).is_err());
        assert!(fit(
            &b,
            &[[4, 6], [4, 5], [0, 4]],
            Finish::Bevel,
            Ratio::new(s, 1).unwrap(),
            12
        )
        .unwrap_err()
        .contains("budget"));
        assert_eq!(b, before);
    }
}

#[test]
fn sweep_preserves_exact_radius_through_the_landing() {
    use num_rational::BigRational;
    let q = |a: i64| BigRational::from_integer(a.into());
    let edges = [[25, 39], [19, 25], [13, 19], [13, 39]];
    for kind in [Finish::Round, Finish::Bevel] {
        let v = fit(&body(BORE), &edges, kind, Ratio::one(), 64).unwrap();
        let mut strips = 0;
        for (f, (_, edge)) in v.body.boundary_regions.iter().zip(&v.origins) {
            if edge.is_none() {
                continue;
            }
            strips += 1;
            let g = &f.region;
            let p = v.body.parents.iter().find(|p| p.id == g.parent_id).unwrap();
            let tangents = [[1, 2], [0, 2], [0, 1]][g.axis];
            let j = g
                .domain
                .iter()
                .position(|k| k[0] != Ratio::zero() || k[1] != Ratio::one())
                .unwrap();
            for i in [0, 2, 5] {
                let mut t = [Ratio::new(1, 3).unwrap(); 3];
                t[g.axis] = if g.upper { Ratio::one() } else { Ratio::zero() };
                let start = if g.domain[j][0] == Ratio::zero() {
                    0
                } else {
                    10
                };
                t[tangents[j]] = Ratio::new(start + i, 15).unwrap();
                let [x, y, z] = p.evaluate(t).unwrap().point;
                let rho2 = (x - q(40)).pow(2) + (y - q(25)).pow(2);
                assert!(rho2 >= q(64) && rho2 <= q(81) && z >= q(9) && z <= q(10));
                match kind {
                    Finish::Round => {
                        assert_eq!((&rho2 + q(80) + (z - q(9)).pow(2)).pow(2), q(324) * rho2)
                    }
                    Finish::Bevel => assert_eq!(rho2, (z - q(1)).pow(2)),
                }
            }
        }
        assert_eq!(strips, edges.len());
        let rotated = moved(body(BORE), 3, -14, 2);
        let w = fit(&rotated, &edges, kind, Ratio::new(3, 1).unwrap(), 64).unwrap();
        assert_eq!(v.origins, w.origins);
    }
}

#[test]
fn shared_placement_needs_independent_operation_footprints() {
    use solidcraft_trivariate::edge_layers::{fit_separated, FinishSet};
    for (b, s) in [(body(BOX), 1), (moved(body(BOX), 7, -5, 1), 7)] {
        let a = FinishSet {
            edges: &[[4, 6]],
            kind: Finish::Round,
            size: Ratio::new(s, 1).unwrap(),
        };
        let b2 = FinishSet {
            edges: &[[5, 7]],
            size: Ratio::new(2 * s, 1).unwrap(),
            ..a
        };
        let separate = fit_separated(&b, &[a, b2], 16).unwrap();
        let other = fit_separated(&b, &[b2, a], 16).unwrap();
        assert_eq!(separate.body, other.body);
        let adjacent = FinishSet {
            edges: &[[4, 5]],
            ..b2
        };
        assert!(fit_separated(&b, &[a, adjacent], 16)
            .unwrap_err()
            .contains("ordered resolution"));
    }
}

#[test]
fn reapply_on_the_modified_boundary_at_a_rounded_pocket_floor() {
    let walls = [[6, 23], [4, 14], [7, 19], [5, 15]];
    let floor = [
        [38, 39],
        [38, 99],
        [39, 43],
        [43, 47],
        [47, 59],
        [59, 63],
        [63, 67],
        [67, 77],
        [77, 81],
        [81, 85],
        [85, 95],
        [95, 99],
    ];
    for (b, s) in [(body(POCKET), 1), (moved(body(POCKET), 3, 55, 2), 3)] {
        let v = fit(&b, &walls, Finish::Round, Ratio::new(4 * s, 1).unwrap(), 64).unwrap();
        let original = v.body.clone();
        let w = fit(
            &v.body,
            &floor,
            Finish::Round,
            Ratio::new(s, 1).unwrap(),
            64,
        )
        .unwrap();
        assert_eq!(w.body.parents.len(), 45);
        assert_eq!(original, v.body);
    }
}

#[test]
fn spherical_tiles_have_a_single_joint_identity_and_known_radius() {
    use num_rational::BigRational;
    let q = |a: i64| BigRational::from_integer(a.into());
    let b = body(BOX);
    let edges: Vec<_> = SharpView::from_body(&b, 1)
        .unwrap()
        .turns
        .into_keys()
        .collect();
    let v = fit(&b, &edges, Finish::Round, Ratio::new(3, 1).unwrap(), 7).unwrap();
    let mut ids = BTreeMap::new();
    for (&i, &joint) in &v.corners {
        *ids.entry(joint).or_insert(0) += 1;
        let f = &v.body.boundary_regions[i];
        let g = &f.region;
        assert!(f.feature.starts_with("corner/"));
        let p = v.body.parents.iter().find(|p| p.id == g.parent_id).unwrap();
        let tangents = [[1, 2], [0, 2], [0, 1]][g.axis];
        let mut t = [Ratio::zero(); 3];
        if g.upper {
            t[g.axis] = Ratio::one()
        }
        for (j, a) in tangents.into_iter().enumerate() {
            t[a] = if g.domain[j][0] == Ratio::zero() {
                Ratio::new(1, 7).unwrap()
            } else {
                Ratio::new(6, 7).unwrap()
            };
        }
        let x = p.evaluate(t).unwrap().point;
        let d2: BigRational = x
            .into_iter()
            .zip([60, 40, 30])
            .map(|(a, d)| (&a - q(3)).pow(2).min((a - q(d - 3)).pow(2)))
            .sum();
        assert_eq!(d2, q(9));
    }
    assert_eq!(ids.len(), 8);
    assert!(ids.values().all(|n| *n == 3));
    let copy = moved(b, 2, 43, 2);
    assert_eq!(
        fit(&copy, &edges, Finish::Round, Ratio::new(6, 1).unwrap(), 7)
            .unwrap()
            .corners,
        v.corners
    );
}

#[test]
fn the_same_chart_closes_the_reentrant_octants() {
    let src = include_str!("regressions/edge_layers/x_boite_interieur_R2.body.json");
    for (b, s) in [(body(src), 1), (moved(body(src), 3, -28, 1), 3)] {
        let e = [
            [4, 6],
            [5, 7],
            [6, 7],
            [4, 5],
            [6, 23],
            [4, 14],
            [7, 19],
            [5, 15],
        ];
        let v = fit(&b, &e, Finish::Round, Ratio::new(s * 2, 1).unwrap(), 16).unwrap();
        assert_eq!(v.corners.len(), 12);
    }
}

#[test]
fn resolve_real_timeline_owners_before_using_a_witness() {
    use solidcraft_trivariate::section_patches::{
        floor_history::FloorRound, solidcraft_columns::Construction,
    };
    let slot = include_str!("regressions/edge_layers/usinage_coins_R4_fond_R1.export.json");
    let transverse =
        include_str!("regressions/edge_layers/x_percage_horizontal_bord_R1.export.json");
    let pocket = include_str!("regressions/poche_L_R1.export.json");
    for (input, expected, feature) in [
        (slot, 45, "feature-4"),
        (transverse, 32, "feature-3"),
        (pocket, 36, "feature-4"),
    ] {
        let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
        let sharp = Construction::plan(&prefix).unwrap().build().unwrap();
        let before = sharp.clone();
        let candidate = edit.analysis_layers(&sharp, 128).unwrap();
        assert_eq!(candidate.body.parents.len(), expected);
        assert!(candidate.body.boundary_regions.iter().any(|r| r
            .lineage
            .field("operation_id")
            .and_then(|k| k.text())
            == Ok(feature)));
        assert_eq!(sharp, before);
    }
    for broken in [
        slot.replacen("F2:-x", "F1:-x", 1),
        slot.replacen("F2:-x", "F2:+x", 1),
        slot.replacen("F2:-x", "F2:unknown", 1),
    ] {
        let (prefix, edit) = FloorRound::split(&parse(&broken).unwrap())
            .unwrap()
            .unwrap();
        let sharp = Construction::plan(&prefix).unwrap().build().unwrap();
        assert!(edit.analysis_layers(&sharp, 128).is_err());
    }
}

#[test]
fn tangent_endings_only_allow_the_named_simple_vertices() {
    use solidcraft_trivariate::section_patches::{
        floor_history::FloorRound, solidcraft_columns::Construction,
    };
    let step = include_str!("regressions/edge_layers/y_marche_aretes_verticales_R3.export.json");
    let rib = include_str!("regressions/edge_layers/g_nervure_pied_R1.export.json");
    let mut seed = 0x95ac41b_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for (input, edges, radius, count) in [
        (step, [[6, 12], [7, 13]], 3, 11),
        (rib, [[7, 22], [11, 18]], 1, 38),
    ] {
        let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
        let original = Construction::plan(&prefix).unwrap().build().unwrap();
        let before = original.clone();
        let candidate = edit.analysis_layers(&original, count).unwrap();
        assert_eq!(candidate.singular_vertices.len(), 2);
        let v = SharpView::from_body(&original, count).unwrap();
        let p = v.plan(&edges).unwrap();
        assert_eq!(
            p.joints
                .values()
                .filter(|j| matches!(j, Joint::Runout { .. }))
                .count(),
            2
        );
        assert!(edit.analysis_layers(&original, count - 1).is_err());
        assert_eq!(original, before);
        for n in 0..25 {
            let mut b = original.clone();
            let scale = 1 + next() % 7;
            let lengths = [2 + next() % 2, 2 + next() % 2, 2 + next() % 2];
            if n > 0 {
                for q in b.parents.iter_mut().flat_map(|p| &mut p.controls) {
                    for i in 0..3 {
                        q[i] *= lengths[i];
                    }
                }
            }
            let b = moved(b, scale, next() % 500 - 250, n);
            let view = fit(
                &b,
                &edges,
                Finish::Round,
                Ratio::new(radius * scale, 1).unwrap(),
                count,
            )
            .unwrap();
            assert_eq!(view.body.parents.len(), count);
            assert_eq!(view.singular_vertices.len(), 2);
            for z in view.singular_vertices {
                assert!(z
                    .point
                    .iter()
                    .all(|t| *t == Ratio::zero() || *t == Ratio::one()));
            }
        }
    }
}

#[path = "references/planar_volume.rs"]
mod planar_volume;

#[test]
fn three_bevels_preserve_the_intersection_of_the_three_half_spaces() {
    use solidcraft_trivariate::{
        exact::bezier::Q,
        section_patches::{floor_history::FloorRound, solidcraft_columns::Construction},
    };
    let input = include_str!("regressions/edge_layers/y_trois_chanfreins_un_coin.export.json");
    let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
    let sharp = Construction::plan(&prefix).unwrap().build().unwrap();
    let v = edit.analysis_layers(&sharp, 64).unwrap();
    assert_eq!(
        planar_volume::volume(&v.body),
        Q::from_integer(39726.into())
    );
    let mut seed = 0xa39cae50_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for n in 0..50 {
        let scale = 1 + next() % 5;
        let lengths = [1 + next() % 8, 1 + next() % 8, 1 + next() % 8];
        let mut b = body(BOX);
        for p in &mut b.parents[0].controls {
            for j in 0..3 {
                p[j] *= lengths[j];
            }
        }
        let b = moved(b, scale, next() % 50 - 25, n);
        let before = b.clone();
        let k = (next() % 8) as usize;
        let edges = [1, 2, 4].map(|d| [k, k ^ d]);
        let r = 1 + next() % 7;
        let v = fit(
            &b,
            &edges,
            Finish::Bevel,
            Ratio::new(r * scale, 1).unwrap(),
            64,
        )
        .unwrap();
        let [x, y, z] = [60 * lengths[0], 40 * lengths[1], 30 * lengths[2]];
        // Pair overlaps have volume r^3/3 each. Triple overlap is r^3/4.
        let four = 4 * x * y * z - 2 * r * r * (x + y + z) + 3 * r.pow(3);
        assert_eq!(
            planar_volume::volume(&v.body),
            Q::new((four * scale.pow(3)).into(), 4.into())
        );
        assert!(v.corners.is_empty() && v.singular_vertices.is_empty());
        assert_eq!(b, before);
    }
}

#[test]
fn mitres_join_a_three_way_round_with_a_common_oriented_arc() {
    use solidcraft_trivariate::exact::bezier::Q;
    let q = |i: i128| Q::from_integer(i.into());
    let edges = [[0, 1], [0, 2], [1, 3], [1, 5], [2, 6]];
    for (rotation, scale, d) in [(0, 1, 0), (2, 3, -49)] {
        let b = moved(body(BOX), scale, d, rotation);
        let vm = fit(
            &b,
            &edges,
            Finish::Round,
            Ratio::new(3 * scale, 1).unwrap(),
            256,
        )
        .unwrap();
        assert_eq!(vm.corners.len(), 3);
        assert!(vm.singular_vertices.is_empty());
        let mut count = 0;
        for (i, (_, edge)) in vm.origins.iter().enumerate() {
            let spherical = vm.corners.contains_key(&i);
            if edge.is_none() && !spherical {
                continue;
            }
            let g = &vm.body.boundary_regions[i].region;
            let p = vm
                .body
                .parents
                .iter()
                .find(|p| p.id == g.parent_id)
                .unwrap();
            let mut t = [Ratio::new(3, 7).unwrap(); 3];
            t[g.axis] = if g.upper { Ratio::one() } else { Ratio::zero() };
            let [u, v, w] = p.evaluate(t).unwrap().point;
            let a = (u - q(d)) / q(scale);
            let b = (v + q(d)) / q(scale);
            let mut x = [
                (&a * q(3) + &b * q(4)) / q(5),
                (b * q(3) - a * q(4)) / q(5),
                (w - q(2 * d)) / q(scale),
            ];
            x.rotate_right(rotation);
            let mut dd = Vec::new();
            for (p, length) in x.into_iter().zip([60, 40, 30]) {
                let t = p.clone().min(q(length) - p);
                assert!(t >= q(0));
                if t < q(3) {
                    dd.push((q(3) - t).pow(2));
                }
            }
            if spherical {
                assert_eq!(dd.len(), 3);
                assert_eq!(dd.iter().sum::<Q>(), q(9));
            } else {
                // In the mitre overlap the other cylinder can also be close.
                // At least one exact support pair must give the nominal radius.
                assert!(dd
                    .iter()
                    .enumerate()
                    .any(|(i, a)| dd[i + 1..].iter().any(|b| a + b == q(9))));
            }
            count += 1;
        }
        assert!(count > vm.corners.len());
    }
}

#[path = "edge_layers/chambers.rs"]
mod chambers;

#[path = "edge_layers/routing.rs"]
mod routing;

#[path = "edge_layers/prisms.rs"]
mod prisms;

#[path = "edge_layers/orientation.rs"]
mod orientation;

#[path = "edge_layers/margins.rs"]
mod margins;

#[path = "edge_layers/transport.rs"]
mod transport;

#[path = "edge_layers/planar_links.rs"]
mod planar_links;

#[path = "references/multiblock_volume.rs"]
mod reference;

// These charts store C0 Bezier strips. Read their original control
// nets in the independent volume oracle without using the kernel extractor.
fn measured(body: &WideNurbsBody) -> f64 {
    let mut blocks = Vec::new();
    for p in &body.parents {
        let d = p.degrees;
        let s = p.shape;
        for k in 0..3 {
            let internal = &p.knots[k][d[k] + 1..s[k]];
            assert!(internal
                .chunk_by(|x, y| x == y)
                .all(|row| row.len() == d[k]));
        }
        for u in (0..s[0] - 1).step_by(d[0]) {
            for v in (0..s[1] - 1).step_by(d[1]) {
                for w in (0..s[2] - 1).step_by(d[2]) {
                    let mut h = Vec::new();
                    for i in u..=u + d[0] {
                        for j in v..=v + d[1] {
                            for k in w..=w + d[2] {
                                h.push(p.controls[(i * s[1] + j) * s[2] + k]);
                            }
                        }
                    }
                    blocks.push(format!(r#"{{"degrees":{d:?},"controls":{h:?}}}"#));
                }
            }
        }
    }
    let input = parse(&format!(r#"{{"blocks":[{}]}}"#, blocks.join(","))).unwrap();
    let (volume, min) = reference::integrate(&input, 14);
    assert!(min > 0.);
    volume
}

#[path = "edge_layers/annular.rs"]
mod annular;

#[path = "edge_layers/bevel_ends.rs"]
mod bevel_ends;

#[path = "edge_layers/on_bevel.rs"]
mod on_bevel;
