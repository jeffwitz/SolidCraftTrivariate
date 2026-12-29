//! Sharp box tools can approach a stock face from either side. An open
//! selection still permits a compact profile when the section certifies.
use super::*;
use solidcraft_trivariate::exact::bezier::Q;

fn signed_volume(b: &WideNurbsBody) -> Q {
    // Independent shoelace sum over the actual extruded control quads.
    // Linear splines can have several spans per parent. Ignore their clock.
    let mut twice = Q::from_integer(0.into());
    for parent in &b.parents {
        let [m, n, k] = parent.shape;
        assert_eq!(parent.degrees, [1; 3]);
        for level in 0..k - 1 {
            let pt = |i: usize, j: usize, z: usize| {
                let h: [i128; 4] = parent.controls[(i * n + j) * k + level + z];
                std::array::from_fn::<Q, 3, _>(|k| Q::new(h[k].into(), h[3].into()))
            };
            let h = pt(0, 0, 1)[2].clone() - &pt(0, 0, 0)[2];
            for i in 0..m {
                for j in 0..n {
                    let [x, y, z] = pt(i, j, 0);
                    assert_eq!(pt(i, j, 1), [x, y, z + &h]);
                    if i + 1 < m && j + 1 < n {
                        let quad = [
                            pt(i, j, 0),
                            pt(i + 1, j, 0),
                            pt(i + 1, j + 1, 0),
                            pt(i, j + 1, 0),
                        ];
                        for (a, b) in quad.iter().zip(quad.iter().cycle().skip(1)) {
                            twice += (&a[0] * &b[1] - &a[1] * &b[0]) * &h;
                        }
                    }
                }
            }
        }
    }
    twice / Q::from_integer(2.into())
}

fn script(seed: u64, trial: usize, shift: usize) -> (String, Q) {
    let mut state = seed;
    let mut rand = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64
    };
    let offset: [i64; 3] = std::array::from_fn(|_| rand() % 401 - 200);
    let s = 1 + rand() % 5;
    let exponent = if trial % 2 == 0 { 0_u32 } else { 8_u32 };
    let [a, b, h] = [24 + rand() % 19, 20 + rand() % 17, 12 + 2 * (rand() % 5)];
    let [x, y] = [6 + rand() % 9, 6 + rand() % 9];
    let [l, w, t] = [a + 2 * x, b + 2 * y, 2 * h];
    let n = 1 + trial % 3;
    let d = 1 + rand() % 3;
    let cut = trial % 2 == 0;
    let high = trial % 4 < 2;
    let z = match (cut, high) {
        (true, true) => t - h,
        (false, true) => t,
        (true, false) => 0,
        (false, false) => -h,
    };
    let perm = |mut v: [i64; 3]| {
        v.rotate_left(shift);
        v
    };
    let pt = |p: [i64; 3]| perm(std::array::from_fn(|i| offset[i] + p[i] * s));
    let position = |p| {
        let [u, v, w] = pt(p);
        format!("[{u}e-{exponent},{v}e-{exponent},{w}e-{exponent}]")
    };
    let block = |id, base, size, op| {
        let [l, w, h] = perm(size).map(|u| s * u);
        let at = position(base);
        format!(
            r#"{{"type":"box","body_names":["Body1"],"operation":"{op}","id":{id},"name":"F{id}","suppressed":false,"corner":{at},"length":"{l}e-{exponent}","width":"{w}e-{exponent}","height":"{h}e-{exponent}"}}"#
        )
    };
    let axis = |k: usize| ["x", "y", "z"][(k + 3 - shift) % 3];
    let mut names = vec![];
    let mut points = vec![];
    for (i, j) in [(0, 0), (1, 0), (1, 1)].into_iter().take(n) {
        let sign = |p| if p == 0 { '-' } else { '+' };
        names.push(format!(
            "F2:{}{}|F2:{}{}",
            sign(i),
            axis(0),
            sign(j),
            axis(1)
        ));
        points.push(position([x + i * a, y + j * b, z + h / 2]));
    }
    let points = points.join(",");
    let cmds=[
        block(1,[0,0,0],[l,w,t],"new_body"),
        block(2,[x,y,z],[a,b,h],if cut{"cut"}else{"join"}),
        format!(r#"{{"type":"chamfer","body":"Body1","id":3,"name":"F3","suppressed":false,"distance":"{}e-{exponent} mm","edges":[{points}],"edge_names":{names:?}}}"#,d*s)
    ].map(|f|format!(r#"{{"command":"timeline.add","params":{{"feature":{f}}}}}"#)).join(",");
    let delta = (a * b * 2 - d * d * n as i64) * h;
    let twice = 2 * l * w * t + if cut { -delta } else { delta };
    (
        format!(r#"{{"omitted":[],"steps":3,"script":{{"commands":[{cmds}]}}}}"#),
        Q::new(
            (twice * s.pow(3)).into(),
            (2 * 10i128.pow(3 * exponent)).into(),
        ),
    )
}

#[test]
fn open_box_section_follows_the_original_support_in_all_frames() {
    for trial in 0..17 {
        let mut reference = None;
        for shift in 0..3 {
            let (src, expected) = script(0x93561 + trial as u64, trial, shift);
            let mut placed = place(&src).unwrap_or_else(|e| panic!("{src}: {e}"));
            assert_eq!(placed.route, FinishRoute::Compact, "{src}");
            for p in &mut placed.body.parents {
                for h in &mut p.controls {
                    h[..3].rotate_right(shift);
                }
            }
            assert_eq!(signed_volume(&placed.body), expected);
            if let Some(b) = &reference {
                assert_eq!(b, &placed.body);
            } else {
                reference = Some(placed.body);
            }
            if trial == 0 {
                let stale = src.replace("|F2:", "|F1:");
                assert!(place(&stale).is_err());
            }
        }
    }
}

// A translated stock and a boss with one rounded upright. No arbitrary
// choice of world axes should change the compact section or its clock.
struct Pose {
    order: [usize; 3],
    signs: [i64; 3],
    offset: [i64; 3],
    factor: i64,
}

impl Pose {
    fn point(&self, x: [i64; 3]) -> [i64; 3] {
        std::array::from_fn(|i| self.offset[i] + self.signs[i] * self.factor * x[self.order[i]])
    }
    fn box_feature(&self, id: i32, op: &str, origin: [i64; 3], dimensions: [i64; 3]) -> String {
        let a = self.point(origin);
        let b = self.point(std::array::from_fn(|i| origin[i] + dimensions[i]));
        let base: [i64; 3] = std::array::from_fn(|i| a[i].min(b[i]));
        let [l, w, h] = self.order.map(|i| dimensions[i] * self.factor);
        format!(
            r#"{{"type":"box","body_names":["Body1"],"operation":"{op}","id":{id},"name":"F{id}","suppressed":false,"corner":{base:?},"length":"{l}","width":"{w}","height":"{h}"}}"#
        )
    }
    fn source(&self) -> String {
        let name = |old: usize| {
            let i = self.order.iter().position(|&a| a == old).unwrap();
            let sign = if self.signs[i] > 0 { '-' } else { '+' };
            format!("F2:{sign}{}", ["x", "y", "z"][i])
        };
        let face = format!("{}|{}", name(0), name(1));
        let at = self.point([24, 17, 23]);
        let r = 15 * self.factor;
        let cmds=[
          self.box_feature(1,"new_body",[0;3],[88,62,18]),
          self.box_feature(2,"join",[24,17,18],[38,27,10]),
          format!(r#"{{"type":"fillet","turn":"auto","overflow":"keep_edges","body":"Body1","id":3,"name":"F3","suppressed":false,"radius":"{r}e-1 mm","edges":[{at:?}],"edge_names":["{face}"]}}"#)
        ].map(|f|format!(r#"{{"command":"timeline.add","params":{{"feature":{f}}}}}"#)).join(",");
        format!(r#"{{"omitted":[],"steps":3,"script":{{"commands":[{cmds}]}}}}"#)
    }
    fn undo(&self, b: &WideNurbsBody) -> Vec<Vec<Vec<Q>>> {
        b.parents
            .iter()
            .map(|p| {
                p.controls
                    .iter()
                    .map(|h| {
                        let mut out = vec![Q::from_integer(0.into()); 4];
                        for (i, &j) in self.order.iter().enumerate() {
                            let num = i128::from(self.signs[i])
                                * (h[i] - i128::from(self.offset[i]) * h[3]);
                            let den = h[3] * i128::from(self.factor);
                            out[j] = Q::new(num.into(), den.into());
                        }
                        out[3] = Q::new(h[3].into(), p.controls[0][3].into());
                        out
                    })
                    .collect()
            })
            .collect()
    }
}

#[test]
fn signed_permutations_preserve_open_round_control_nets() {
    let mut comparison = None;
    let mut count = 0;
    for mut order in [[0, 1, 2], [1, 2, 0], [2, 0, 1]] {
        for parity in [1, -1] {
            for x in [1, -1] {
                for y in [1, -1] {
                    count += 1;
                    let pose = Pose {
                        order,
                        signs: [x, y, x * y * parity],
                        offset: [-count, count + 17, 41 - count],
                        factor: 1 + count % 3,
                    };
                    let source = pose.source();
                    let placed = place(&source).unwrap_or_else(|e| panic!("{source}: {e}"));
                    assert_eq!(placed.route, FinishRoute::Compact, "{source}");
                    let state = pose.undo(&placed.body);
                    if let Some(expected) = &comparison {
                        assert_eq!(expected, &state, "{source}");
                    } else {
                        comparison = Some(state);
                    }
                    if count == 2 {
                        let lost = source.replace("|F2:", "|F7:");
                        assert!(place(&lost).is_err());
                    }
                }
            }
            order.swap(0, 1);
        }
    }
    assert_eq!(count, 24);
}
