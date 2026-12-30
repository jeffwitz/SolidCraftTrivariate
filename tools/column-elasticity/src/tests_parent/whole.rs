//! Independent prism and support-pair oracles for the tensor trace path.
use super::*;
use parents::{Grading, Load, Study};

fn prism(d: [i128; 3], turn: bool, offset: i128, swap: bool, weighted: bool) -> WideNurbsBody {
    let mut b = pair(d, turn, offset, swap, false);
    // Raise the second ceiling to remove the step. The two charts still
    // reverse or transpose their tangents and have independent gauges.
    for h in &mut b.parents[1].controls {
        h[2] = 2 * h[2] - offset * h[3];
    }
    b.boundary_regions
        .retain(|f| f.region.axis != 0 || !f.region.upper);
    b.interfaces[0].first.domain[1][1] = Ratio::one();
    if weighted {
        // Vary the common bilinear denominator at one corner only.
        // This is a nonseparable chart with all six sides still planar.
        let key = b.parents[0].controls[4];
        for p in &mut b.parents {
            for h in &mut p.controls {
                if *h == key {
                    *h = h.map(|x| x / 8 * 9);
                }
            }
        }
    }
    for h in &mut b.parents[1].controls {
        *h = h.map(|x| 3 * x);
    }
    b
}

fn study(b: &WideNurbsBody, swap: bool, h: f64) -> Study {
    let p = pressure(b, swap, h);
    Study {
        fixed: vec![p.fixed],
        loads: vec![(p.loaded, Load::Pressure(p.pressure))],
        body_force: [0.; 3],
        young: p.young,
        poisson: p.poisson,
        spacing: h,
        depth: p.depth,
        order: p.order,
    }
}

#[test]
fn proportional_whole_faces_have_the_uniaxial_solution() -> Result<()> {
    let mut state = 0x9ca3d5u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        state
    };
    for k in 0..50 {
        let scale = (1 + draw() % 5) as i128;
        let d = [2, 3, 1].map(|x| scale * (x + (draw() % 3) as i128));
        let turn = k % 2 != 0;
        let swap = k % 4 < 2;
        let mut b = prism(d, turn, draw() as i128 % 401 - 200, swap, k % 3 != 0);
        let id = k / 2 % 2;
        b.parents[id] = b.parents[id].elevate_degree(1 + k % 2, 4 + k % 5).unwrap();
        let other = 1 - id;
        b.parents[other] = b.parents[other].elevate_degree(2 - k % 2, 4).unwrap();
        let before = b.to_json();
        let p = study(&b, swap, scale as f64 * 3.);
        let (f, spacing) = parents::solve_automatic(
            &b,
            &p,
            &[[Some(0.); 3]],
            Grading::Supports { shoulders: false },
        )?;
        assert_eq!(spacing, p.spacing);
        let expected = (4 * d.into_iter().product::<i128>()) as f64;
        assert!((f.volume / expected - 1.).abs() < 1e-10, "{k}");
        assert!(
            (2. * f.energy * p.young / (expected * 9.) - 1.).abs() < 1e-9,
            "{k}"
        );
        for parent in 0..2 {
            let s = f.sample(parent, [0.46, 0.19, 0.72])?;
            let i = usize::from(!turn);
            assert!((s.stress[i][i] + 3.).abs() < 1e-8, "{k} {:?}", s.stress);
        }
        assert_eq!(b.to_json(), before);
    }
    Ok(())
}

#[test]
fn explicit_over_budget_spacing_is_never_coarsened() {
    let b = prism([40, 40, 20], true, -5, true, true);
    let p = study(&b, true, 1.);
    let before = b.to_json();
    let err = parents::solve_study(&b, &p).err().unwrap().to_string();
    assert!(err.contains("stiffness blocks"), "{err}");
    assert_eq!(p.spacing, 1.);
    assert_eq!(b.to_json(), before);
}
