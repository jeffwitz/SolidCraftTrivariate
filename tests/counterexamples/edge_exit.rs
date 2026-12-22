//! A tangent contact is not two openings; do not fabricate one by snapping.
use super::source::*;

#[test]
fn no_grazing_or_substituted_exit() {
    for p in PLACEMENTS {
        let mut part = freeform();
        part.slope = q(2);
        let saved = part.oblique(p).unwrap();
        let before = saved.body().to_json().to_string();
        for contact in [14, 45] {
            part.slope = q(60) / q(contact);
            assert_eq!(
                part.oblique(p).unwrap_err(),
                "non-transverse box edge contact"
            );
        }
        part.slope = q(0);
        assert_eq!(
            part.oblique(p).unwrap_err(),
            "invalid side exit stock or direction"
        );
        part.slope = q(2);
        part.arcs.pop();
        assert_eq!(part.oblique(p).unwrap_err(), "open sketch cycle");
        let mut doubled = round();
        doubled.slope = q(2);
        doubled.arcs.extend(doubled.arcs.clone());
        assert_eq!(
            doubled.oblique(p).unwrap_err(),
            "expected one transverse chord"
        );
        assert_eq!(before, saved.body().to_json().to_string());
    }
}
