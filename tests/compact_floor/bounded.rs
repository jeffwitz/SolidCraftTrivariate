use super::*;
use num_rational::BigRational as Q;
use solidcraft_trivariate::section_patches::floor_round::{
    round_floor_eased, round_floor_eased_bounded,
};

fn trial(mut b: WideNurbsBody, scale: i128, axis: usize, shift: [i128; 3], slope: i128) {
    let mut law = FloorRadius {
        radius: rat(scale, 1),
        origin: [rat(0, 1); 3],
        gradient: [rat(0, 1); 3],
    };
    law.gradient[axis] = rat(slope, 40);
    law.origin[axis] = rat(35 * scale + shift[0], 1);
    for p in &mut b.parents {
        for h in &mut p.controls {
            let g = *h;
            for j in 0..3 {
                h[(j + axis) % 3] = g[j] * scale + shift[j] * g[3];
            }
        }
    }
    let before = b.to_json();
    assert!(round_floor_eased(&b, FLOOR, "bound", law).is_err());
    let out = round_floor_eased_bounded(&b, FLOOR, "bound", law).unwrap();
    assert_eq!(out.interfaces, b.interfaces);
    assert_eq!(before, b.to_json());
    let mut seen = [false; 2];
    let q = |x: i128| Q::from_integer(x.into());
    let z = (axis + 2) % 3;
    let y = (axis + 1) % 3;
    for f in &out.boundary_regions {
        let Ok(cert) = f.metadata.field("approximation") else {
            continue;
        };
        assert_eq!(
            cert.field("relative_to_local_radius").unwrap().text(),
            Ok("1/1000000")
        );
        let r = &f.region;
        seen[usize::from(r.axis == 2)] = true;
        if r.axis == 2 {
            continue;
        }
        let p = out.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let old = b.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let mut u = [rat(i128::from(r.upper), 1); 3];
        let k = 1 - r.axis;
        for i in 0..=12 {
            u[k] = rat(i, 12);
            u[2] = r.domain[1][0];
            let rail = old.evaluate(u).unwrap();
            let at = p.evaluate(u).unwrap();
            let xdiff = &at.point[axis] - &rail.point[axis];
            let ydiff = &at.point[y] - &rail.point[y];
            let lift = &at.point[z] - q(4 * scale + shift[2]);
            // Project the station back to the original rail. At the seam
            // the ideal normal offset is exactly twice the vertical lift.
            assert_eq!(
                &xdiff * &rail.derivatives[k][axis] + &ydiff * &rail.derivatives[k][y],
                q(0)
            );
            let norm2 = &xdiff * &xdiff + &ydiff * &ydiff;
            let ideal = q(4) * &lift * &lift;
            let square = |v: Q| &v * &v;
            let spare = q(1) / q(1_000_000);
            assert!(norm2 <= &ideal * square(q(1) + &spare));
            assert!(norm2 >= &ideal * square(q(1) - &spare));
            if i % 4 == 0 {
                assert_eq!(norm2, ideal)
            }
        }
    }
    assert!(seen.into_iter().all(|v| v));
}

#[test]
fn public_bounded_rail() {
    let b = source(None);
    let perturbed = rational::swept(&b, 10, true);
    trial(perturbed.clone(), 1, 0, [0; 3], 1);
    trial(perturbed, 3, 2, [7, -13, 4], -1);
    let severe = rational::swept(&b, 2, true);
    let before = severe.to_json();
    assert_eq!(
        round_floor_eased_bounded(&severe, FLOOR, "bound", slope()).unwrap_err(),
        "normal deviation not certified over complete span"
    );
    assert_eq!(severe.to_json(), before);
}
#[test]
fn public_bounded_conic() {
    let b = rational::conics(&source(None), 64);
    trial(b.clone(), 1, 0, [0; 3], 1);
    trial(b, 2, 1, [-4, 6, 9], -1);
}

#[test]
fn generated_bounded_rail() {
    let b = source(None);
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    for _ in 0..50 {
        let rail = rational::swept(&b, 10 + next() % 5, true);
        trial(
            rail,
            1 + next() % 4,
            (next() % 3) as usize,
            std::array::from_fn(|_| next() % 31 - 15),
            if next() % 2 == 0 { 1 } else { -1 },
        )
    }
}
