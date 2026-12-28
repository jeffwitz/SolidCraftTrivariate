//! Public long-edge case and similarity copies. No broad campaign.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::{section, whole},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i128) -> Q {
    Q::from_integer(a.into())
}
fn base() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/trihedral_saddles.json")).unwrap())
        .unwrap()
}
fn box_body(l: [i128; 3]) -> WideNurbsBody {
    let mut b = base();
    for (i, h) in b.parents[0].controls.iter_mut().enumerate() {
        *h = from_fn(|j| {
            if j == 3 {
                1
            } else {
                l[j] * ((i >> (2 - j)) & 1) as i128
            }
        })
    }
    b
}
fn move_stock(b: &mut WideNurbsBody, scale: i128) {
    for v in &mut b.parents {
        for h in &mut v.controls {
            let [x, y, z, w] = *h;
            *h = [
                scale * z + 13 * w,
                scale * x - 137 * w,
                scale * y + 51 * w,
                w,
            ];
        }
    }
}
fn roll(b: &WideNurbsBody, k: usize, end: [bool; 2], radius: i128) -> whole::RoundedStock {
    whole::construct(b, &b.parents[0].id, k, end, r(radius, 1), [1, 8], "new").unwrap()
}
#[test]
fn long_edges() {
    let sizes = [80, 50, 10];
    for (lengths, scale, k, upper) in [
        (sizes, 1, 0, [false, false]),
        (sizes, 1, 1, [false, true]),
        (sizes, 3, 0, [true, true]),
        ([8000, 50, 10], 2, 0, [true, false]),
        (sizes, 1, 2, [false, true]),
    ] {
        let mut b = box_body(lengths);
        if scale != 1 {
            move_stock(&mut b, scale)
        }
        let s = section::construct(
            &b,
            &b.parents[0].id,
            k,
            upper,
            [r(2, 5), r(3, 5)],
            r(scale, 1),
            1,
            2,
            "new",
        )
        .unwrap();
        let full = roll(&b, k, upper, scale);
        assert_eq!(s.max_deviation_mm, q(0));
        assert_eq!(full.max_deviation_mm, q(0));
        for (body, lo, hi) in [
            (&full.body, q(0), q(1)),
            (
                &s.body,
                Q::new(2.into(), 5.into()),
                Q::new(3.into(), 5.into()),
            ),
        ] {
            let mut n = 0;
            for f in &body.boundary_regions {
                if f.feature != "new/rolling_surface" {
                    continue;
                }
                n += 1;
                let v = body.parent(&f.region.parent_id).unwrap();
                for a in [0, 1] {
                    for j in [0, 1, 3, 4] {
                        let p = v.evaluate([r(a, 1), r(j, 4), r(0, 1)]).unwrap().point;
                        let p = if scale == 1 {
                            p
                        } else {
                            [
                                (&p[1] + q(137)) / q(scale),
                                (&p[2] - q(51)) / q(scale),
                                (&p[0] - q(13)) / q(scale),
                            ]
                        };
                        assert_eq!(p[k], q(lengths[k]) * if a == 0 { &lo } else { &hi });
                        let radial = |i: usize| {
                            let t = (k + 1 + i) % 3;
                            let center = if upper[i] { lengths[t] - 1 } else { 1 };
                            (&p[t] - q(center)).pow(2)
                        };
                        assert_eq!(radial(0) + radial(1), q(1))
                    }
                }
            }
            assert_eq!(n, 2);
        }
    }
}
#[test]
fn reject_oversize_or_bad_budget() {
    let b = box_body([80, 50, 10]);
    let old = b.to_json();
    for (radius, spans) in [(10, [1, 8]), (0, [1, 8]), (1, [0, 8]), (1, [1, 7])] {
        assert!(whole::construct(
            &b,
            &b.parents[0].id,
            0,
            [false; 2],
            r(radius, 1),
            spans,
            "new"
        )
        .is_err());
    }
    assert_eq!(old, b.to_json())
}

fn pocket() -> WideNurbsBody {
    let source = parse(include_str!("regressions/rectangular_floor.export.json")).unwrap();
    solidcraft_trivariate::section_patches::columns::placed_cells_wide(&source, None)
        .unwrap()
        .0
        .body
}

#[test]
fn shared_edge_keeps_neighbors() {
    let original = pocket();
    assert_eq!((original.parents.len(), original.interfaces.len()), (5, 8));
    for (a, b, scale, c) in [
        (0, 3, 1, [79, 1]),
        (1, 0, 1, [79, 49]),
        (2, 1, 1, [1, 49]),
        (3, 2, 1, [1, 1]),
        (0, 3, 3, [79, 1]),
    ] {
        let mut src = original.clone();
        if scale != 1 {
            move_stock(&mut src, scale);
        }
        let apply = |id, sign| {
            whole::construct(
                &src,
                &format!("column1/patch{id}_layer0"),
                2,
                [sign, false],
                r(scale, 1),
                [1, 8],
                "new",
            )
            .unwrap()
            .body
        };
        let result = apply(a, false);
        assert_eq!(result, apply(b, true));
        assert_eq!(result.interfaces, src.interfaces);
        assert_eq!(result.parents.len(), src.parents.len());
        assert_eq!(
            result
                .parents
                .iter()
                .filter(|v| src.parent(&v.id).unwrap() == *v)
                .count(),
            3
        );
        for f in &src.boundary_regions {
            if f.region.axis == 2 || f.region.upper {
                assert!(result.boundary_regions.contains(f))
            }
        }
        let mut halves = 0;
        for f in result
            .boundary_regions
            .iter()
            .filter(|f| f.feature == "new/rolling_surface")
        {
            halves += 1;
            let [u, v] =
                f.region.domain[0].map(|d| Q::new(d.numerator().into(), d.denominator().into()));
            let t = (&u + &v) / q(2);
            let mid = r(t.numer().try_into().unwrap(), t.denom().try_into().unwrap());
            for z in [0, 1] {
                for w in [f.region.domain[0][0], mid, f.region.domain[0][1]] {
                    let p = result
                        .parent(&f.region.parent_id)
                        .unwrap()
                        .evaluate([w, r(0, 1), r(z, 1)])
                        .unwrap()
                        .point;
                    let p = if scale == 1 {
                        p
                    } else {
                        [
                            (&p[1] + q(137)) / q(scale),
                            (&p[2] - q(51)) / q(scale),
                            (&p[0] - q(13)) / q(scale),
                        ]
                    };
                    assert_eq!(p[2], q(z * 10));
                    assert_eq!((&p[0] - q(c[0])).pow(2) + (&p[1] - q(c[1])).pow(2), q(1));
                }
            }
        }
        assert_eq!(halves, 2);
        assert_eq!(
            WideNurbsBody::from_json(&parse(&result.to_json().to_string()).unwrap()).unwrap(),
            result
        );
    }
}
#[test]
fn fail_closed_on_truncated_or_oversized_shared_edge() {
    let b = pocket();
    let before = b.to_json();
    for (ends, radius) in [([false, true], 1), ([false, false], 15)] {
        assert!(whole::construct(
            &b,
            "column1/patch0_layer0",
            2,
            ends,
            r(radius, 1),
            [1, 8],
            "new"
        )
        .is_err());
    }
    assert_eq!(b.to_json(), before)
}

use solidcraft_trivariate::edge_ops::rolling::{apply, Request, Seed, Stroke};

fn pnt([x, y, z]: [i128; 3], s: i128) -> [Ratio; 3] {
    if s == 1 {
        [x, y, z]
    } else {
        [s * z + 13, s * x - 137, s * y + 51]
    }
    .map(|a| r(a, 1))
}

#[test]
fn tangent_chain_matches_the_previous_full_floor() {
    use solidcraft_trivariate::section_patches::{
        columns::placed_cells_wide, floor_round::round_floor,
    };
    let raw = parse(include_str!(
        "regressions/closed_arc_columns/cases/blind_obround_slot.export.json"
    ))
    .unwrap();
    let mut b = placed_cells_wide(&raw, None).unwrap().0.body;
    let floor = "composite/feature-2,feature-3,feature-4/end";
    for s in [1, 3] {
        if s != 1 {
            move_stock(&mut b, s)
        }
        let expected = round_floor(&b, floor, "chain", r(s, 1)).unwrap();
        let wall = b
            .boundary_regions
            .iter()
            .position(|f| {
                f.region.axis != 2
                    && f.lineage.field("sketch_entity_id").and_then(|x| x.text())
                        == Ok("feature-2/0")
            })
            .unwrap();
        let seed = Seed {
            wall,
            at: pnt([35, 20, 4], s),
        };
        let ordered = [Stroke {
            seed,
            radius: r(s, 1),
            operation: "chain",
        }];
        let got = apply(
            &b,
            Request::Chains {
                floor,
                ordered: &ordered,
            },
        )
        .unwrap();
        assert_eq!(got.body, expected);
    }
}

#[test]
fn three_incident_edges_and_ordered_radii() {
    let mut b = pocket();
    let floor = "feature/feature-2/loop-0/lower";
    for s in [1, 3] {
        if s != 1 {
            move_stock(&mut b, s)
        }
        let seed = |side: usize, p| Seed {
            wall: b
                .boundary_regions
                .iter()
                .position(|w| {
                    w.lineage.field("sketch_entity_id").and_then(|v| v.text())
                        == Ok(format!("feature-2/{side}").as_str())
                })
                .unwrap(),
            at: pnt(p, s),
        };
        let a = seed(3, [20, 25, 4]);
        let d = seed(2, [40, 35, 4]);
        let other = seed(1, [60, 25, 4]);
        let turn = |seeds| {
            apply(
                &b,
                Request::Vertex {
                    floor,
                    seeds,
                    radius: r(s, 1),
                    operation: "all",
                },
            )
        };
        let corner = turn([a, d]).unwrap().body;
        let roles = |b: &WideNurbsBody, role: &str| {
            b.boundary_regions
                .iter()
                .any(|f| f.lineage.field("role").and_then(|v| v.text()) == Ok(role))
        };
        for role in ["floor_round", "rolling_corner", "upright_round"] {
            assert!(roles(&corner, role))
        }
        let series = |u, v| {
            apply(
                &b,
                Request::Chains {
                    floor,
                    ordered: &[
                        Stroke {
                            seed: a,
                            radius: r(u * s, 1),
                            operation: "first",
                        },
                        Stroke {
                            seed: d,
                            radius: r(v * s, 1),
                            operation: "second",
                        },
                    ],
                },
            )
        };
        let equal = series(1, 1).unwrap().body;
        assert_eq!(corner.parents, equal.parents);
        assert_eq!(corner.interfaces, equal.interfaces);
        let unequal = series(2, 1).unwrap().body;
        assert!(roles(&unequal, "rolling_corner"));
        assert_ne!(unequal.parents, equal.parents);
        let snapshot = b.to_json();
        assert!(series(1, 2).is_err());
        assert!(turn([a, other]).is_err());
        assert!(turn([a, a]).is_err());
        assert!(turn([a, Seed { at: a.at, ..d }]).is_err());
        assert_eq!(snapshot, b.to_json());
    }
}

#[test]
fn bevel_vertex_matches_existing_trihedral() {
    for s in [1, 3] {
        let mut b = box_body([80, 50, 10]);
        if s != 1 {
            move_stock(&mut b, s);
        }
        let parent = b.parents[0].id.as_str();
        let upper = [true, false, true];
        let setbacks = [r(s, 1), r(2 * s, 1), r(3 * s, 1)];
        let expected = solidcraft_trivariate::edge_ops::trihedral::chamfer(
            &b, parent, upper, setbacks, "bevel",
        )
        .unwrap();
        let out = apply(
            &b,
            Request::BevelVertex {
                parent,
                upper,
                setbacks,
                operation: "bevel",
            },
        )
        .unwrap();
        assert_eq!(expected, out.body);
    }
}

#[test]
fn continue_only_on_the_verified_previous_body() {
    for s in [1, 3] {
        let mut b = pocket();
        if s != 1 {
            move_stock(&mut b, s)
        }
        let floor = "feature/feature-2/loop-0/lower";
        let a = Stroke {
            seed: Seed {
                wall: 17,
                at: pnt([20, 25, 4], s),
            },
            radius: r(2 * s, 1),
            operation: "first",
        };
        let d = Stroke {
            seed: Seed {
                wall: 16,
                at: pnt([40, 35, 4], s),
            },
            radius: r(s, 1),
            operation: "second",
        };
        let prefix = [a];
        let first = apply(
            &b,
            Request::Chains {
                floor,
                ordered: &prefix,
            },
        )
        .unwrap()
        .body;
        let mut restored =
            WideNurbsBody::from_json(&parse(&first.to_json().to_string()).unwrap()).unwrap();
        let run = |current: &WideNurbsBody, next| {
            apply(
                current,
                Request::Continue {
                    source: &b,
                    floor,
                    prefix: &prefix,
                    next,
                },
            )
        };
        let direct = apply(
            &b,
            Request::Chains {
                floor,
                ordered: &[a, d],
            },
        )
        .unwrap()
        .body;
        assert_eq!(run(&restored, d).unwrap().body, direct);
        assert!(run(
            &restored,
            Stroke {
                operation: "first",
                ..d
            }
        )
        .is_err());
        assert!(run(
            &restored,
            Stroke {
                radius: r(3 * s, 1),
                ..d
            }
        )
        .is_err());
        assert_eq!(restored, first);
        restored.boundary_regions[0].feature.push_str("/changed");
        let before = restored.to_json();
        assert_eq!(
            run(&restored, d).err(),
            Some("stale rolling prefix or modified operand")
        );
        assert_eq!(restored.to_json(), before);
    }
}
