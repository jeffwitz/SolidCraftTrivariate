//! No projection, snapping or alternative exit on refusal.
use super::source::*;

#[test]
fn misses_or_touches_the_far_edge() {
    let mut broken = freeform();
    broken.arcs.pop();
    let mut doubled = round();
    doubled.arcs.extend(doubled.arcs.clone());
    for p in PLACEMENTS {
        let saved = freeform().build(p).unwrap();
        let before = saved.body().to_json().to_string();
        let mut candidate = freeform();
        // xmax = 45 mm. Exit at exactly z=60 or one input quantum beyond.
        for depth in [60_000_000, 60_000_001] {
            candidate.slope = q(depth) / q(45_000_000);
            assert_eq!(
                candidate.build(p).unwrap_err(),
                "opening hull not strictly inside adjacent-face corridor"
            );
        }
        candidate.slope = q(0);
        assert_eq!(
            candidate.build(p).unwrap_err(),
            "invalid side exit stock or direction"
        );
        assert_eq!(broken.build(p).unwrap_err(), "open sketch cycle");
        assert_eq!(
            doubled.build(p).unwrap_err(),
            "no certified polar correspondence for side exit"
        );
        assert_eq!(before, saved.body().to_json().to_string());
    }
}

#[test]
fn shallow_ray_fails_quality_not_coverage() {
    let mut candidate = oval();
    candidate.slope = q(1) / q(500);
    for p in PLACEMENTS {
        let reason = candidate.build(p).unwrap_err();
        assert_eq!(reason, "side exit orientation or quality not proved");
    }
}
