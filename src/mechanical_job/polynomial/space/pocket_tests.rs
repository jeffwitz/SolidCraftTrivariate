use super::build_certified;
use crate::{json::parse, nurbs_body::NurbsBody};

#[test]
fn native_sharp_and_filleted_pocket_span_certificates() {
    let cases = [
        (
            include_str!("../../../../tests/regressions/pocket_source_domain/compact.json"),
            9,
            123,
            4,
        ),
        (
            include_str!(
                "../../../../docs/reviews/compact-pocket-fillet-rails/native-feature.json"
            ),
            13,
            171,
            8,
        ),
    ];
    for (history, cells, dofs, rails) in cases {
        let history = parse(history).unwrap();
        let body = NurbsBody::from_json(history.field("body").unwrap()).unwrap();
        let original = body.to_json();
        let space = build_certified(&body, cells).unwrap();
        assert!(build_certified(&body, cells - 1).is_err());
        assert_eq!(space.cells.len(), cells);
        assert_eq!(space.ndof, dofs);
        assert_eq!(
            space.cells.iter().map(|c| c.rails.len()).sum::<usize>(),
            rails
        );
        assert_eq!(body.to_json(), original);
    }
}
