use super::*;
use num_rational::BigRational as Q;
use solidcraft_trivariate::section_patches::floor_round::round_floor_eased;
fn q(x: i128) -> Q {
    Q::from_integer(x.into())
}

fn trial(
    mut b: WideNurbsBody,
    floor: &str,
    scale: i128,
    axis: usize,
    shift: [i128; 3],
    slope: i128,
) {
    let mut law = FloorRadius {
        radius: rat(scale, 1),
        origin: [rat(0, 1); 3],
        gradient: [rat(0, 1); 3],
    };
    law.gradient[axis] = rat(slope, 80);
    law.origin[axis] = rat(35 * scale + shift[0], 1);
    for p in &mut b.parents {
        for h in &mut p.controls {
            let g = *h;
            for j in 0..3 {
                h[(j + axis) % 3] = g[j] * scale + shift[j] * g[3];
            }
        }
    }
    b.parents.reverse();
    let out = round_floor_eased(&b, floor, "ease", law).unwrap();
    assert_eq!(b.interfaces, out.interfaces);
    let z = (axis + 2) % 3;
    let mut seen = false;
    for f in &out.boundary_regions {
        let r = &f.region;
        if r.axis == 2 || f.feature != "feature/ease/floor-round" {
            continue;
        }
        let p = out.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let k = 1 - r.axis;
        let point = |u, h| {
            let mut t = [rat(i128::from(r.upper), 1); 3];
            t[k] = u;
            t[2] = h;
            p.evaluate(t).unwrap()
        };
        let [lo, hi] = r.domain[1];
        for pair in p.knots[k].windows(2).filter(|v| v[0] != v[1]) {
            let (a, b) = (pair[0], pair[1]);
            let height = |u| point(u, hi).point[z].clone() - q(4 * scale + shift[2]);
            for u in [a, b] {
                let x = &point(u, hi).point[axis];
                assert_eq!(
                    height(u),
                    q(scale) + (x - q(35 * scale + shift[0])) * q(slope) / q(80)
                );
                for h in [lo, mean([lo, hi]), hi] {
                    assert_eq!(point(u, h).derivatives[k][z], q(0));
                }
            }
            // Unique cubic interpolating endpoint radii with zero derivatives.
            let expected = (q(27) * height(a) + q(5) * height(b)) / q(32);
            assert_eq!(height(mean([a, mean([a, b])])), expected);
            seen |= height(a) != height(b);
        }
    }
    assert!(seen);
}
#[test]
fn public_eased_stations() {
    let b = source(None);
    let pocket = built(include_str!(
        "../regressions/closed_arc_columns/cases/rounded_pocket_blind.export.json"
    ));
    for (m, j, v) in [(1, 0, [0; 3]), (2, 1, [3, 7, -9])] {
        trial(b.clone(), FLOOR, m, j, v, 1);
        trial(
            pocket.clone(),
            "composite/feature-2,feature-3,feature-4,feature-5,feature-6,feature-7/end",
            m,
            j,
            v,
            -1,
        );
        trial(rational::swept(&b, 10, false), FLOOR, m, j, v, 1)
    }
    let before = b.to_json();
    let mut law = slope();
    law.gradient[2] = rat(1, 2);
    assert!(round_floor_eased(&b, FLOOR, "ease", law).is_err());
    law.gradient = [rat(-1, 15), rat(0, 1), rat(0, 1)];
    assert!(round_floor_eased(&b, FLOOR, "ease", law).is_err());
    assert_eq!(before, b.to_json());
}
#[test]
fn generated_eased_stations() {
    let b = source(None);
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    for _ in 0..50 {
        trial(
            b.clone(),
            FLOOR,
            1 + next() % 5,
            (next() % 3) as usize,
            std::array::from_fn(|_| next() % 31 - 15),
            if next() % 2 == 0 { 1 } else { -1 },
        )
    }
}
