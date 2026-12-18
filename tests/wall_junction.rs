//! Lattice oracle for curved material with multiple interacting tunnels.
use solidcraft_trivariate::{
    bracket::BracketBlock,
    exact::bezier::Q,
    incidence::BlockSide,
    section_patches::mixed_sweep::post::wall_junction::{from_complex, NativeExtraction},
};
use std::collections::{BTreeMap, BTreeSet};
type At = [i64; 3];
type Design = Vec<(BlockSide, String)>;
struct Sample {
    blocks: Vec<BracketBlock>,
    design: Design,
    cells: Vec<At>,
    marked: BTreeMap<At, BTreeSet<String>>,
}
fn corners(at: At) -> impl Iterator<Item = At> {
    (0..8).map(move |i| std::array::from_fn(|k| at[k] + ((i >> k) & 1)))
}
fn box_net(at: At, dims: At, bend: i64) -> Vec<[i64; 4]> {
    let [x, y, z] = at;
    // X,Y,Z = scaled lattice plus a global quadratic shear in Z.
    let mut net = vec![];
    for i in 0..=2 {
        let quadratic = [x * x, x * (x + 1), (x + 1) * (x + 1)][i];
        for j in 0..=1 {
            for k in 0..=1 {
                net.push([
                    (2 * x + i as i64) * dims[0],
                    (y + j) * dims[1],
                    (z + k) * dims[2] + bend * quadratic,
                    1,
                ]);
            }
        }
    }
    net
}
fn make(shape: At, seed: u32, void: impl Fn(At) -> Option<String>) -> Sample {
    let dims = [2 + seed % 5, 6 + (seed >> 4) % 11, 7 + (seed >> 8) % 9].map(i64::from);
    let mut s = Sample {
        blocks: vec![],
        design: vec![],
        cells: vec![],
        marked: BTreeMap::new(),
    };
    for x in 0..shape[0] {
        for y in 0..shape[1] {
            for z in 0..shape[2] {
                let at = [x, y, z];
                if void(at).is_some() {
                    continue;
                }
                let id = format!("b-{}", (s.blocks.len() as u32) ^ seed);
                let controls = box_net(at, dims, i64::from(seed % 3) - 1);
                s.cells.push(at);
                s.blocks.push(BracketBlock {
                    id: id.clone(),
                    degrees: [2, 1, 1],
                    controls,
                });
                for axis in 0..3 {
                    for upper in [false, true] {
                        let mut other = at;
                        other[axis] += if upper { 1 } else { -1 };
                        let name = if other[axis] < 0 || other[axis] >= shape[axis] {
                            "outside".to_owned()
                        } else if let Some(name) = void(other) {
                            name
                        } else {
                            continue;
                        };
                        for v in corners(at).filter(|v| v[axis] == at[axis] + i64::from(upper)) {
                            s.marked.entry(v).or_default().insert(name.clone());
                        }
                        s.design.push((
                            BlockSide {
                                block: id.clone(),
                                axis,
                                upper,
                            },
                            name,
                        ));
                    }
                }
            }
        }
    }
    s
}
fn transform(s: &mut Sample) {
    for b in &mut s.blocks {
        for p in &mut b.controls {
            let [x, y, z, w] = *p;
            *p = [3 * z + 17 * w, 3 * x - 51 * w, 3 * y + 4 * w, w];
        }
    }
}
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
// Evaluate the actual degree-raised net using the closed-form quadratic
// polar values (no use of production degree elevation or gluing).
fn check(s: &Sample) -> NativeExtraction {
    let out = from_complex(&s.blocks, &s.design, s.blocks.len()).unwrap();
    let spline = &out.spline;
    for e in &spline.elements {
        let b = &s.blocks[e.parent];
        let net = spline.bernstein(e);
        for (i, p) in net.iter().enumerate() {
            let [u, v, w] = [(i / 16) as i64, (i / 4 % 4) as i64, (i % 4) as i64];
            let rows = [[3, 0, 0], [1, 2, 0], [0, 2, 1], [0, 0, 3]][u as usize];
            for c in 0..4 {
                let a = |k: usize| b.controls[k][c];
                let n = rows[0] * a(0)
                    + rows[1] * a(4)
                    + rows[2] * a(8)
                    + v * (a(2) - a(0))
                    + w * (a(1) - a(0));
                assert_eq!(p[c].clone() * q(3), q(n));
            }
        }
    }
    let mut adjacency = BTreeSet::new();
    for (f, &priority) in spline.faces.iter().zip(&out.plan.priority) {
        let [a, b] = f.pair.map(|i| s.cells[i]);
        let mut next = a;
        next[f.axis] += 1;
        assert_eq!(next, b);
        assert!(adjacency.insert((a, b)));
        let m: Vec<_> = corners(a)
            .filter(|v| v[f.axis] == b[f.axis])
            .filter_map(|v| s.marked.get(&v).map(BTreeSet::len))
            .collect();
        assert_eq!(priority, (m.iter().copied().max().unwrap_or(0), m.len()));
    }
    for &a in &s.cells {
        for k in 0..3 {
            let mut b = a;
            b[k] += 1;
            assert_eq!(s.cells.contains(&b), adjacency.contains(&(a, b)));
        }
    }
    check_groups(s, &out);
    check_rails(s, &out);
    out
}
// Build connected components by set intersections on lattice coordinates,
// independently of the extractor's union of homogeneous index classes.
fn check_groups(s: &Sample, out: &NativeExtraction) {
    let mut hits: BTreeMap<_, BTreeSet<_>> = s
        .cells
        .iter()
        .enumerate()
        .map(|(i, &a)| {
            (
                i,
                corners(a)
                    .filter(|v| s.marked.get(v).is_some_and(|x| x.len() > 1))
                    .collect(),
            )
        })
        .filter(|(_, v): &(_, BTreeSet<_>)| !v.is_empty())
        .collect();
    for zone in &out.plan.zones {
        let (first, mut vertices) = hits.pop_first().unwrap();
        let mut cells = vec![first];
        while let Some((&j, _)) = hits.iter().find(|(_, v)| !vertices.is_disjoint(v)) {
            vertices.extend(hits.remove(&j).unwrap());
            cells.push(j);
        }
        cells.sort_unstable();
        assert_eq!(zone.elements, cells);
        assert_eq!(
            zone.peak,
            vertices.iter().map(|v| s.marked[v].len()).max().unwrap()
        );
        let expected: BTreeSet<_> = vertices.iter().flat_map(|v| s.marked[v].iter()).collect();
        assert_eq!(
            zone.walls
                .iter()
                .map(|&i| &out.wall_names[i])
                .collect::<BTreeSet<_>>(),
            expected
        );
    }
    assert!(hits.is_empty());
}
fn invariant(mut s: Sample) -> NativeExtraction {
    let original = check(&s);
    transform(&mut s);
    s.design.reverse();
    let moved = check(&s);
    assert_eq!(original.plan, moved.plan);
    assert_eq!(original.spline.rows, moved.spline.rows);
    original
}
#[test]
fn seeded_multiple_intersections() {
    let mut seed = 0x11a2b3c4u32;
    for i in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let n = 1 + i % 4;
        let s = make([2 * n + 1, 3, 3], seed, |[x, y, z]| {
            // One long bore crossing independent lateral/vertical bores.
            if y == 1 && z == 1 {
                Some("long".into())
            } else if x % 2 == 1 && y == 1 {
                Some(format!("up{x}"))
            } else if x % 2 == 1 && z == 1 {
                Some(format!("across{x}"))
            } else {
                None
            }
        });
        let out = invariant(s);
        assert_eq!(out.wall_names.len(), (2 * n + 2) as usize);
        assert!(out.plan.zones.iter().any(|g| g.peak >= 3));
    }
}
#[test]
fn separated_repetitions_do_not_merge_on_name() {
    let s = make([8, 3, 1], 121, |[x, y, _]| {
        (y == 1 && (x == 1 || x == 6)).then(|| "same".into())
    });
    let out = invariant(s);
    assert_eq!(out.plan.zones.len(), 2);
    assert!(out.plan.zones.iter().all(|z| z.peak == 2));
}
#[test]
fn refusal_preserves_native_input() {
    let s = make([2, 1, 1], 7, |_| None);
    let run = |s: &Sample, limit| {
        let before = (s.blocks.clone(), s.design.clone());
        assert!(from_complex(&s.blocks, &s.design, limit).is_err());
        assert_eq!(before, (s.blocks.clone(), s.design.clone()));
    };
    run(&s, 1);
    let mut s = s;
    let last = s.design.pop().unwrap();
    run(&s, 2);
    s.design.push(last);
    s.blocks[0].controls[0][3] = 0;
    run(&s, 2);
    s.blocks[0].controls[0][3] = 1;
    for p in &mut s.blocks[0].controls {
        *p = p.map(|x| 2 * x);
    }
    assert!(matches!(
        from_complex(&s.blocks, &s.design, 2),
        Err("post_homogeneous_trace")
    ));
}

fn check_rails(s: &Sample, out: &NativeExtraction) {
    let mut expected = BTreeMap::<_, BTreeSet<_>>::new();
    for (side, name) in &s.design {
        let at = s.cells[s.blocks.iter().position(|b| b.id == side.block).unwrap()];
        for a in corners(at).filter(|v| v[side.axis] == at[side.axis] + i64::from(side.upper)) {
            for k in 0..3 {
                if k == side.axis || a[k] != at[k] {
                    continue;
                }
                let mut b = a;
                b[k] += 1;
                expected.entry((a, b)).or_default().insert(name);
            }
        }
    }
    expected.retain(|_, names| names.len() > 1);
    let coord = |row: usize| {
        let a = s.cells[row / 64];
        std::array::from_fn::<_, 3, _>(|k| 3 * a[k] + ((row / [16, 4, 1][k]) % 4) as i64)
    };
    for rail in &out.plan.rails {
        assert!(!rail.spans.is_empty());
        for spans in rail.spans.windows(2) {
            assert_eq!(spans[0][3], spans[1][0]);
            assert_eq!(s.marked[&coord(spans[0][3]).map(|v| v / 3)].len(), 2);
        }
        for edge in &rail.spans {
            let [a, b, c, d] = edge.map(coord);
            for k in 0..3 {
                assert_eq!(a[k] % 3, 0);
                assert_eq!(d[k] % 3, 0);
                assert_eq!(3 * b[k], 2 * a[k] + d[k]);
                assert_eq!(3 * c[k], a[k] + 2 * d[k]);
            }
            let mut corners = [a, d].map(|p| p.map(|v| v / 3));
            corners.sort();
            let names = expected.remove(&(corners[0], corners[1])).unwrap();
            assert_eq!(
                rail.walls
                    .iter()
                    .map(|&i| &out.wall_names[i])
                    .collect::<BTreeSet<_>>(),
                names
            );
        }
    }
    assert!(expected.is_empty());
}

#[test]
fn wall_priority_wins_against_default_axis_but_not_against_incompatible_jets() {
    let mut s = make([2, 2, 1], 11, |_| None);
    let baseline = check(&s);
    assert!(baseline
        .spline
        .faces
        .iter()
        .filter(|f| f.axis == 0)
        .all(|f| f.order == 2));
    for (side, name) in &mut s.design {
        if side.axis == 0 && !side.upper {
            *name = "protected".into();
        }
    }
    let result = from_complex(&s.blocks, &s.design, 4).unwrap();
    assert_eq!(result.plan.rails.len(), 1);
    assert!(result
        .spline
        .faces
        .iter()
        .any(|f| f.axis == 1 && f.order == 2));
    // Modify a transverse derivative, leaving the entire common trace intact.
    for b in s.blocks.iter_mut().step_by(2) {
        for (i, p) in b.controls.iter_mut().enumerate() {
            if i / 2 % 2 == 0 {
                p[2] += 1;
            }
        }
    }
    let result = from_complex(&s.blocks, &s.design, 4).unwrap();
    assert!(result
        .spline
        .faces
        .iter()
        .filter(|f| f.axis == 1)
        .all(|f| f.order == 0));
}

#[test]
fn four_way_meeting_has_no_diagonal_rail() {
    let mut s = make([2, 2, 1], 90, |_| None);
    for (side, name) in &mut s.design {
        if side.axis == 2 && !side.upper {
            let i = s.blocks.iter().position(|b| b.id == side.block).unwrap();
            *name = format!("patch{i}");
        }
    }
    for _ in 0..2 {
        let out = from_complex(&s.blocks, &s.design, 4).unwrap();
        assert_eq!(out.plan.zones.len(), 1);
        assert_eq!(out.plan.zones[0].peak, 4);
        assert_eq!(out.plan.zones[0].walls.len(), 5);
        let mut pairs = BTreeSet::new();
        for r in &out.plan.rails {
            let names = r.walls.map(|i| out.wall_names[i].as_str());
            if !names.contains(&"outside") {
                pairs.insert(names);
            }
        }
        assert_eq!(
            pairs,
            BTreeSet::from([
                ["patch0", "patch1"],
                ["patch0", "patch2"],
                ["patch1", "patch3"],
                ["patch2", "patch3"]
            ])
        );
        transform(&mut s);
    }
}

#[path = "references/rail_layers.rs"]
mod layers;
