use super::*;
use solidcraft_trivariate::constraint_system::Ratio;

fn side(id: &str, w: i128, pattern: usize) -> WideNurbsVolume {
    let mut v = WideNurbsVolume {
        id: id.into(),
        degrees: [2, 2, 1],
        shape: [3, 3, 2],
        knots: [2, 2, 1].map(|d| {
            (0..=1)
                .flat_map(|x| vec![Ratio::new(x, 1).unwrap(); d + 1])
                .collect()
        }),
        controls: vec![],
    };
    for [i, j, k] in coordinates(v.shape) {
        let bump = match pattern {
            0 => 0,
            1 => i,
            2 => j,
            _ => usize::from(i == 1 && j == 1),
        };
        let d = w * (2 + bump as i128);
        v.controls
            .push([d * i as i128, d * j as i128, d * k as i128, d]);
    }
    v
}

#[test]
fn gauge_and_interior_variation_in_oriented_subfaces() {
    for seed in 1..=50 {
        let a = side("a", seed, 0);
        let b = side("b", seed + 3, seed as usize % 4);
        let x = BoundaryRegion::whole(&a, 2, true).unwrap();
        let mut y = BoundaryRegion::whole(&b, 2, false).unwrap();
        let swap = seed % 2 == 0;
        if seed % 3 == 0 {
            y.domain[1][1] = Ratio::new(1, 2).unwrap();
        }
        let l = Trace::new(&a, &x, [0, 1], [false; 2]);
        let r = Trace::new(
            &b,
            &y,
            if swap { [1, 0] } else { [0, 1] },
            [seed % 3 == 0, seed % 5 == 0],
        );
        let mut expected = match seed % 4 {
            0 => [false, false],
            1 => [true, false],
            2 => [false, true],
            _ => [true, true],
        };
        if swap {
            expected.reverse();
        }
        assert_eq!(varying(&l, &r).unwrap(), expected);
        assert_eq!(varying(&r, &l).unwrap(), expected);
    }
}
#[test]
fn only_matched_interior_positions_change_and_creases_are_retained() {
    let a = side("a", 1, 0);
    let b = side("b", 1, 1);
    let x = BoundaryRegion::whole(&a, 2, true).unwrap();
    let mut y = BoundaryRegion::whole(&b, 2, false).unwrap();
    y.domain[1][1] = Ratio::new(1, 2).unwrap();
    let l = Trace::new(&a, &x, [0, 1], [false; 2]);
    let r = Trace::new(&b, &y, [1, 0], [true, false]);
    let mut plans = BTreeMap::from([
        (a.id.clone(), Plan::default()),
        (b.id.clone(), Plan::default()),
    ]);
    let q = |x: i128| int(x) / int(8);
    plans.get_mut("a").unwrap()[0] = [(q(0), 1), (q(2), 1), (q(4), 3), (q(6), 1), (q(8), 1)].into();
    plans.get_mut("b").unwrap()[1] = [(q(0), 1), (q(1), 1), (q(2), 1), (q(4), 1)].into();
    raise(&mut plans, &l, &r, 0);
    assert_eq!(
        plans["a"][0],
        [(q(0), 1), (q(2), 1), (q(4), 3), (q(6), 2), (q(8), 1)].into()
    );
    assert_eq!(
        plans["b"][1],
        [(q(0), 1), (q(1), 2), (q(2), 2), (q(4), 1)].into()
    );
}
