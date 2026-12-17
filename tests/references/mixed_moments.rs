//! Feed generated plans to the same numerical study without a persisted format.
use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::direct;
use std::io::Write;
use std::process::{Command, Stdio};

#[allow(dead_code)]
#[path = "../../examples/mixed_moments.rs"]
mod helper;

fn generated(mut seed: u32, cases: i64, reserved: bool, circular: bool) {
    let mut child = Command::new("python3")
        .args(["tests/references/mixed_moments.py", "--batch"])
        .env("PYTHONPATH", "scripts:scripts/experiments")
        .env("OPENBLAS_NUM_THREADS", "1")
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    for i in 0..cases {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let shift = if reserved { 29 - 7 * i } else { i * 3 - 41 };
        let (base, req, exact) = if circular {
            fixture(1, 2, i == 0, 31, true)
        } else {
            fixture(seed, scale, i % 2 == 0, shift, false)
        };
        for rounded in [false, true] {
            if circular && rounded {
                continue;
            }
            let plan = direct::plan(&base, &req, rounded.then(|| q(scale))).unwrap();
            if !circular {
                let r3 = q(if rounded { scale.pow(3) } else { 0 });
                assert_eq!(plan.volume, &exact - q(460) * &r3 / q(3), "pair {i}");
                assert_eq!(plan.volume_pi, q(38) * r3, "pair {i}");
            }
            let pi = std::f64::consts::PI;
            let loss = (160. * (1. - pi / 4.) - 4. * (5. / 3. - pi / 2.)) * (scale as f64).powi(3);
            let oracle = if circular {
                80_f64.powi(3) - pi * 64. * 144. + 16. * 512. / 3.
            } else {
                exact.to_f64().unwrap() - if rounded { loss } else { 0. }
            };
            let case = if circular {
                "circle"
            } else if reserved {
                "reserved"
            } else {
                "diamond"
            };
            writeln!(
                input,
                "{case}-{i}-{rounded} {oracle} {}",
                u8::from(reserved && i == 0 && rounded)
            )
            .unwrap();
            let a = plan.prepare(4096).unwrap().extract().unwrap();
            let b = plan.compatible(4096).unwrap();
            for net in [Some(a), Some(b), None] {
                helper::emit(&mut input, &plan, net, false, false).unwrap();
            }
        }
    }
    drop(input);
    assert!(child.wait().unwrap().success());
}

#[test]
#[ignore = "T3 section moments"]
fn development() {
    generated(0x9322_d107, 50, false, false);
}

#[test]
#[ignore = "T3 section moments"]
fn circles() {
    generated(0, 2, false, true);
}

#[test]
#[ignore = "T3 section moments after implementation freeze"]
fn reserved() {
    generated(0x5ca1_ab1e, 10, true, false);
}

#[test]
#[ignore = "T3 reserved affine rails after implementation freeze"]
fn fresh_lines() {
    generated(0x7d06_2c5e, 10, true, false);
}
