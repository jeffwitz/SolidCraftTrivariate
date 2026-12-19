use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::post::{
    wall_junction::layers::{build, Layers},
    Row,
};

fn cube(seed: u32) -> Sample {
    let mut s = make([1; 3], seed, |_| None);
    for (side, name) in &mut s.design {
        *name = format!("{:?}", (side.axis, side.upper));
    }
    s
}
fn crossing(n: i64, seed: u32) -> Sample {
    make([2 * n + 1, 3, 3], seed, |[x, y, z]| {
        if y == 1 && z == 1 {
            Some("long".into())
        } else if x % 2 == 1 && y == 1 {
            Some(format!("up{x}"))
        } else if x % 2 == 1 && z == 1 {
            Some(format!("across{x}"))
        } else {
            None
        }
    })
}
#[test]
fn opposite_bands() {
    let s = cube(9);
    for (budget, expected) in [(8, 8), (12, 12), (18, 18), (27, 27)] {
        let out = build(&s.blocks, &s.design, &(q(1) / q(4)), budget).unwrap();
        assert_eq!(out.children.len(), expected);
        verify(&s, &out);
        assert!(out.spline.faces.iter().all(|f| f.order == 2));
        assert_eq!(
            out.spline.controls.len(),
            out.sheets
                .iter()
                .map(|s| 4 + s.cuts.len())
                .product::<usize>()
        );
    }
}
#[test]
fn multi_tunnels() {
    for n in 1..=4 {
        let mut s = crossing(n, 136 + n as u32);
        for _ in 0..2 {
            let out = build(&s.blocks, &s.design, &(q(1) / q(3)), 8 * s.blocks.len()).unwrap();
            eprintln!(
                "{n}: parents {}, rails {}, leaves {}, splines {}, C2 {}",
                s.blocks.len(),
                out.source.plan.rails.len(),
                out.children.len(),
                out.spline.controls.len(),
                out.spline.faces.iter().filter(|f| f.order == 2).count()
            );
            assert!(out.children.len() > s.blocks.len());
            verify(&s, &out);
            transform(&mut s);
        }
    }
}

// Closed form for the quadratic shear pulled back to a child box: cubic
// Bernstein ordinates of 1, t and t^2 are 1, i/3 and i(i-1)/6.
fn geometry(s: &Sample, out: &Layers) {
    let mut volume = vec![q(0); s.cells.len()];
    for (j, child) in out.children.iter().enumerate() {
        let e = &out.spline.elements[j];
        assert_eq!(e.parent, child.source);
        let b = &s.blocks[e.parent];
        let h = child.bounds.each_ref().map(|[a, b]| {
            assert!(q(0) <= *a && a < b && *b <= q(1));
            b - a
        });
        volume[e.parent] += &h[0] * &h[1] * &h[2];
        let linear: [Vec<_>; 3] = std::array::from_fn(|k| {
            (0..4)
                .map(|i| &child.bounds[k][0] + &h[k] * q(i) / q(3))
                .collect()
        });
        let a = &child.bounds[0][0];
        let quadratic: Vec<_> = (0..4)
            .map(|i| a * a + q(2 * i) * a * &h[0] / q(3) + q(i * (i - 1)) * &h[0] * &h[0] / q(6))
            .collect();
        let net = out.spline.bernstein(e);
        for (i, p) in net.iter().enumerate() {
            for k in 0..4 {
                let c = |j: usize| b.controls[j][k];
                let value = q(c(0))
                    + q(2 * (c(4) - c(0))) * &linear[0][i / 16]
                    + q(c(8) - 2 * c(4) + c(0)) * &quadratic[i / 16]
                    + q(c(2) - c(0)) * &linear[1][i / 4 % 4]
                    + q(c(1) - c(0)) * &linear[2][i % 4];
                assert_eq!(p[k], value);
            }
        }
        for prev in out.children[..j].iter().filter(|c| c.source == e.parent) {
            assert!(child
                .bounds
                .iter()
                .zip(&prev.bounds)
                .any(|(b, c)| b[0] >= c[1] || c[0] >= b[1]));
        }
    }
    assert!(volume.iter().all(|v| *v == q(1)));
}

fn zero(terms: &[(&Row, Q)]) {
    let mut map = BTreeMap::<usize, Q>::new();
    for (row, w) in terms {
        for (j, v) in *row {
            *map.entry(*j).or_default() += w * v;
        }
    }
    assert!(map.values().all(|v| *v == q(0)));
}
fn jets(out: &Layers) {
    let spline = &out.spline;
    for e in &spline.elements {
        let columns = spline.rows[e.first..e.first + 64]
            .iter()
            .flatten()
            .map(|p| p.0)
            .collect::<BTreeSet<_>>();
        assert_eq!(columns.len(), 64);
    }
    for (j, f) in spline.faces.iter().enumerate() {
        let d = [16, 4, 1][f.axis];
        let [a, b] = f.pair.map(|i| &out.children[i]);
        let [lo, hi] = [a, b].map(|c| &c.bounds[f.axis][1] - &c.bounds[f.axis][0]);
        let [l, r] = if let Some(source) = out.face_sources[j] {
            let orig = &out.source.spline.faces[source];
            assert_eq!(f.order, orig.order);
            assert_eq!(orig.axis, f.axis);
            assert_eq!(orig.pair, [a.source, b.source]);
            [&orig.left * lo, (q(1) - &orig.left) * hi]
        } else {
            assert_eq!(f.order, 2);
            assert_eq!(a.source, b.source);
            [lo, hi]
        };
        let [left, right] = f.pair.map(|i| spline.elements[i].first);
        for k in (0..64).filter(|k| k / d % 4 == 0) {
            let x = |t: usize| &spline.rows[left + k + (3 - t) * d];
            let y = |t: usize| &spline.rows[right + k + t * d];
            assert_eq!(x(0), y(0));
            if f.order > 0 {
                assert_eq!(&f.left * (&l + &r), l);
                zero(&[
                    (x(0), r.clone()),
                    (x(1), -&r),
                    (y(1), -&l),
                    (y(0), l.clone()),
                ]);
            }
            if f.order == 2 {
                zero(&[
                    (x(0), &r * &r),
                    (x(1), -q(2) * &r * &r),
                    (x(2), &r * &r),
                    (y(0), -&l * &l),
                    (y(1), q(2) * &l * &l),
                    (y(2), -&l * &l),
                ]);
            }
        }
    }
}

fn boundary(s: &Sample, out: &Layers) {
    let mut areas = BTreeMap::<_, Q>::new();
    for (&(cell, axis, high), &name) in &out.boundary {
        let child = &out.children[cell];
        assert_eq!(child.bounds[axis][high as usize], q(i64::from(high)));
        let side = BlockSide {
            block: s.blocks[child.source].id.clone(),
            axis,
            upper: high,
        };
        let area = child
            .bounds
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != axis)
            .map(|(_, [a, b])| b - a)
            .product::<Q>();
        *areas
            .entry((side, out.wall_names[name].clone()))
            .or_default() += area;
    }
    assert_eq!(areas, s.design.iter().cloned().map(|p| (p, q(1))).collect());
}

// Incidence oracle: two lattice endpoints, not extraction row equality.
fn ribbons(s: &Sample, out: &Layers) {
    let point = |i: usize| {
        std::array::from_fn::<_, 3, _>(|k| s.cells[i / 64][k] + (i / [16, 4, 1][k] % 4 / 3) as i64)
    };
    let mut expected = BTreeMap::<_, BTreeSet<_>>::new();
    for (r, rail) in out.source.plan.rails.iter().enumerate() {
        for (k, span) in rail.spans.iter().enumerate() {
            let [a, b] = [point(span[0]), point(span[3])];
            for (p, &at) in s.cells.iter().enumerate() {
                if corners(at).any(|v| v == a) && corners(at).any(|v| v == b) {
                    for (i, c) in out
                        .children
                        .iter()
                        .enumerate()
                        .filter(|(_, c)| c.source == p)
                    {
                        if (0..3).filter(|&j| a[j] == b[j]).all(|j| {
                            let v = a[j] - at[j];
                            c.bounds[j][v as usize] == q(v)
                        }) {
                            expected.entry(i).or_default().insert((r, k));
                        }
                    }
                }
            }
        }
    }
    for (i, c) in out.children.iter().enumerate() {
        assert_eq!(
            c.ribbons.iter().copied().collect::<BTreeSet<_>>(),
            expected.remove(&i).unwrap_or_default()
        );
    }
}

fn verify(s: &Sample, out: &Layers) {
    geometry(s, out);
    boundary(s, out);
    ribbons(s, out);
    jets(out);
    assert!(out.spline.controls.len() > out.source.spline.controls.len());
}

#[test]
fn seeded_layers() {
    let mut seed = 0x5f36ab23u32;
    for i in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let mut s = make([2, 2, 1], seed, |[x, y, _]| {
            (x == 1 && y == 1).then(|| "pocket".into())
        });
        for (face, name) in &mut s.design {
            if name == "pocket" || (i % 2 == 0 && face.axis == 2 && !face.upper) {
                *name = format!("wall-{}", face.axis);
            }
        }
        let width = q(1) / q(2 + i % 4);
        let budget = 24 + (i as usize * 7) % 58;
        let original = build(&s.blocks, &s.design, &width, budget).unwrap();
        verify(&s, &original);
        transform(&mut s);
        s.design.reverse();
        let moved = build(&s.blocks, &s.design, &width, budget).unwrap();
        verify(&s, &moved);
        assert_eq!(original.sheets, moved.sheets);
        assert_eq!(original.children, moved.children);
        assert_eq!(original.spline.rows, moved.spline.rows);
        assert!(original.children.len() <= budget);
        for child in &original.children {
            for [lo, hi] in &child.bounds {
                assert!(hi - lo >= width);
            }
        }
    }
}

#[test]
fn rational_box() {
    let mut s = cube(42);
    // X=(2u)/(1+u), Y=v, Z=w, W=1+u.
    let b = &mut s.blocks[0];
    b.degrees = [1; 3];
    b.controls = (0..8)
        .map(|i| {
            let w = 1 + i / 4;
            [2 * (i / 4), w * (i / 2 % 2), w * (i % 2), w]
        })
        .collect();
    for moved in [false, true] {
        let out = build(&s.blocks, &s.design, &(q(1) / q(4)), 27).unwrap();
        jets(&out);
        boundary(&s, &out);
        ribbons(&s, &out);
        for (c, e) in out.children.iter().zip(&out.spline.elements) {
            for (i, p) in out.spline.bernstein(e).iter().enumerate() {
                let [u, v, z] = std::array::from_fn(|k| {
                    let [a, b] = &c.bounds[k];
                    a + (b - a) * q((i / [16, 4, 1][k] % 4) as i64) / q(3)
                });
                let w = q(1) + &u;
                let expected = if moved {
                    [
                        (q(3) * z + q(17)) * &w,
                        q(6) * u - q(51) * &w,
                        (q(3) * v + q(4)) * &w,
                        w,
                    ]
                } else {
                    [q(2) * u, v * &w, z * &w, w]
                };
                assert_eq!(*p, expected);
            }
        }
        transform(&mut s);
    }
}

#[test]
fn refusal_is_atomic() {
    let s = cube(1);
    let original = (s.blocks.clone(), s.design.clone());
    for (width, budget, err) in [
        (q(0), 100, "rail_width"),
        (q(2) / q(3), 100, "rail_width"),
        (q(1) / q(3), 7, "rail_cell_budget"),
    ] {
        assert_eq!(build(&s.blocks, &s.design, &width, budget).err(), Some(err));
        assert_eq!(original, (s.blocks.clone(), s.design.clone()));
    }
    let smooth = make([1; 3], 9, |_| None);
    assert_eq!(
        build(&smooth.blocks, &smooth.design, &(q(1) / q(3)), 100).err(),
        Some("rail_no_seam")
    );
}

#[test]
fn preserve_crease_and_first_derivative_only() {
    for (control_row, order) in [(1, 0), (2, 1)] {
        let mut s = make([2, 1, 1], 11, |_| None);
        for (face, name) in &mut s.design {
            if face.axis == 1 && !face.upper {
                *name = "base".into();
            }
        }
        // A shear on the right, zero at the joint. The second row
        // changes its tangent, the last changes only the second jet.
        for p in &mut s.blocks[1].controls[4 * control_row..4 * (control_row + 1)] {
            p[2] += 1;
        }
        for _ in 0..2 {
            let out = build(&s.blocks, &s.design, &(q(1) / q(4)), 50).unwrap();
            verify(&s, &out);
            assert_eq!(out.source.spline.faces[0].order, order);
            assert!(out.face_sources.iter().filter(|s| s.is_some()).count() > 1);
            transform(&mut s);
        }
    }
}

#[test]
fn isolated_seam_does_not_cross_a_void() {
    let mut s = make([4, 1, 1], 25, |[x, _, _]| {
        (x == 1).then(|| "outside".to_owned())
    });
    for (side, name) in &mut s.design {
        if side.block == s.blocks[0].id && side.axis == 0 && !side.upper {
            *name = "cap".into();
        }
    }
    for _ in 0..2 {
        let out = build(&s.blocks, &s.design, &(q(1) / q(4)), 100).unwrap();
        verify(&s, &out);
        assert_eq!(out.children.iter().filter(|c| c.source != 0).count(), 2);
        let mut controls = [BTreeSet::new(), BTreeSet::new()];
        for e in &out.spline.elements {
            controls[(e.parent == 0) as usize].extend(
                out.spline.rows[e.first..e.first + 64]
                    .iter()
                    .flatten()
                    .map(|p| p.0),
            );
        }
        assert!(controls[0].is_disjoint(&controls[1]));
        transform(&mut s);
    }
}
