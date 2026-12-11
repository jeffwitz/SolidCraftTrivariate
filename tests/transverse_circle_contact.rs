use num_traits::{Signed, Zero};
use solidcraft_trivariate::{exact::bezier::Q, section_patches::left_circle_contacts};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

#[test]
fn exact_and_irrational_crossings_on_the_blended_pocket() {
    let center = [q(4, 1), q(4, 1)];
    for (offset, exact) in [(q(3, 5), true), (q(1, 2), false)] {
        let ordinates = [&center[1] - &offset, &center[1] + &offset];
        let contacts = left_circle_contacts(&center, &q(1, 1), &ordinates).unwrap();
        assert_eq!(contacts[0].t, -&contacts[1].t);
        for (event, ideal_y) in contacts.iter().zip(ordinates) {
            assert_eq!(event.error_mm.is_zero(), exact);
            if exact {
                assert_eq!(event.point, [q(16, 5), ideal_y]);
            } else {
                assert!(event.error_mm <= q(1, 1000));
                assert!((&event.point[1] - ideal_y).abs() <= event.error_mm);
            }
        }
    }
}

#[test]
fn seeded_translated_scaled_contacts_have_certified_physical_error() {
    let mut seed = 278314_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) as i64
    };
    for _ in 0..50 {
        let center = [q(next() % 1000 - 500, 7), q(next() % 1000 - 500, 9)];
        let radius = q(1 + next() % 100, 8);
        let offsets = [-q(1 + next() % 98, 100), q(1 + next() % 98, 100)];
        let ordinates = offsets.map(|offset| &center[1] + offset * &radius);
        let events = left_circle_contacts(&center, &radius, &ordinates).unwrap();
        for (event, y) in events.iter().zip(ordinates) {
            let dx = &center[0] - &event.point[0];
            let dy = &center[1] - &event.point[1];
            assert_eq!(&dx * &dx + &dy * &dy, &radius * &radius);
            let d = y - &center[1];
            let y_err = &event.point[1] - &center[1] - &d;
            let x2 = &radius * &radius - &d * &d;
            // Independent squared-distance oracle; remove the sole square root
            // algebraically. dx >= 0 and x_ideal = center.x - sqrt(x2).
            let lhs = &dx * &dx + &x2 + &y_err * &y_err - &event.error_mm * &event.error_mm;
            assert!(lhs <= Q::zero() || &lhs * &lhs <= q(4, 1) * &dx * &dx * x2);
            assert!(event.error_mm <= q(1, 1000));
        }
    }
}

#[test]
fn rejects_tangency_missing_intersections_and_inverted_side_planes() {
    let center = [Q::zero(), Q::zero()];
    for (lo, hi) in [(-1, 0), (0, 1), (2, 3), (0, 0), (1, -1)] {
        assert!(left_circle_contacts(&center, &q(1, 1), &[q(lo, 1), q(hi, 1)]).is_err());
    }
}
