//! Exercise the real plugin export boundary on a SolidCraft timeline.
use super::{Candidate, placed_candidate};
const ACTIVE: &str =
    include_str!("../../../../tests/regressions/edge_layers/on_bevel_join_ring.export.json");
const TERMINAL: &str =
    include_str!("../../../../tests/regressions/edge_layers/beveled_pocket.export.json");

#[test]
fn the_bevel_enclosure_and_scope_reach_the_companion_export() {
    for (raw, bound) in [(ACTIVE, Some("1/1000000")), (TERMINAL, None)] {
        let Candidate {
            info,
            net,
            step,
            evidence,
        } = placed_candidate(raw, false).unwrap();
        assert!(evidence.is_none());
        assert_eq!(info["analysis_copy"], true);
        assert_eq!(info["cad_operand_updated"], false);
        assert_eq!(info["finish_route"], "edge_layers");
        assert_eq!(info["profile_bound_mm"].as_str(), bound);
        assert_eq!(info["host_verified"], false);
        assert_eq!(info["analysis_admitted"], false);
        assert!(step.contains("MANIFOLD_SOLID_BREP"));
        assert_eq!(
            net.contains("dual_plane_residual_full_strip"),
            bound.is_some()
        );
    }
    let stale = ACTIVE.replace("F3:blend", "F1:blend");
    assert_ne!(stale, ACTIVE);
    assert!(placed_candidate(&stale, false).is_err());
}
