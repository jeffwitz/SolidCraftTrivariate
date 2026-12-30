//! Polynomial extrusions with a parabolic cap. Values here are test data.
use super::*;
use crate::{
    curved_skeleton::coons,
    section_patches::jacobian3::{verdict, Verdict},
};

fn parabolic_cap(k: usize, w: i64, h: i64, travel: i64) -> NurbsVolume {
    let q = |x: i64| Q::from_integer(x.into());
    let pt = |x, y| [q(x), q(y), q(1)];
    let edge = |s| vec![pt(0, 0), pt(0, s * h), pt(w, 2 * s * h)];
    let (u, v, net) = coons(
        [edge(-1), vec![pt(w, 2 * h), pt(w, 0)]],
        [edge(1), vec![pt(w, -2 * h), pt(w, 0)]],
    )
    .unwrap();
    let controls = net
        .iter()
        .flat_map(|p| {
            [0, travel].map(|z| {
                let mut xyz = [&p[0] + q(k as i64), &p[1] - q(w), q(z - h)];
                xyz.rotate_right(k % 3);
                let [x, y, z] = xyz;
                [x, y, z, p[2].clone()]
            })
        })
        .collect::<Vec<_>>();
    let degrees = [u, v, 1];
    let knots = degrees.map(|n| [vec![Ratio::zero(); n + 1], vec![Ratio::one(); n + 1]].concat());
    NurbsVolume::from_exact("cap".into(), degrees, knots, [u + 1, v + 1, 2], &controls).unwrap()
}

#[test]
fn generated_extrusion_frames_and_scales() {
    let mut seed = 0x164c_be73_u32;
    let mut admitted = 0;
    let mut incompatible = 0;
    for k in 0..64 {
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i64::from(seed >> 16) % 9 + 1
        };
        let scale = draw();
        let (w, h) = (scale * draw(), scale * draw());
        let p = parabolic_cap(k, w, h, scale * draw());
        let src = section(&p).unwrap();
        // Keep the entire sequence, including the original long caps.
        // On x=w*t^2, y=2*h*t the squared speed is 4*(w^2*t^2+h^2).
        // A non-affine change of clock would break the original neighbor.
        if w * w + h * h > (crate::tolerance::SECTION_SPEED_RATIO as i64 * h).pow(2) {
            assert!(split_diagonal(src.sides).is_err());
            incompatible += 1;
            continue;
        }
        admitted += 1;
        let charts = split_diagonal(src.sides.clone()).unwrap();
        assert_eq!(charts.len(), 6);
        for c in &charts {
            let child = src.extrude("chart".into(), c).unwrap();
            assert!(matches!(
                verdict(child.degrees, &child.controls, &[]),
                Verdict::Certified
            ));
        }
    }
    assert!(
        admitted >= 50 && incompatible > 0,
        "{admitted} admitted, {incompatible} incompatible"
    );
    eprintln!("{admitted} admitted, {incompatible} incompatible");
}

#[test]
fn skew_and_variable_weight_do_not_enter_the_product_path() {
    let p = parabolic_cap(0, 2, 3, 4);
    for index in [0, 2, 3] {
        let mut other = p.clone();
        other.controls[3][index] += 1;
        assert!(section(&other).is_err());
    }
}
