//! Two adjacent prisms, with a shorter rotated neighbor creating the
//! interior boundary of an interface strictly inside an unsplit parent span.
use super::*;
use crate::{
    bracket::BracketBlock, json::object, nurbs_body::DesignBoundaryRegion,
    nurbs_interface::VolumeInterface, nurbs_volume::NurbsVolume,
};

fn test_body(seed: u32) -> NurbsBody {
    let pick = seed.wrapping_mul(1664525).wrapping_add(1013904223);
    let half_height = 1 + i64::from(pick % 5);
    let full_height = half_height + 1 + i64::from(seed % 7);
    let turn = seed % 4;
    let rotation = seed as usize % 3;
    let mut parents = Vec::new();
    for patch in 0..2 {
        let controls = (0..8)
            .map(|i| {
                let (j, k) = (i / 2 % 2, i % 2);
                let (v, w) = match if patch == 0 { 0 } else { turn } {
                    0 => (j, k),
                    1 => (1 - k, j),
                    2 => (1 - j, 1 - k),
                    _ => (k, 1 - j),
                };
                let xyz = [
                    (patch + i / 4) * 4,
                    3 * v,
                    w * if patch == 0 { full_height } else { half_height },
                ];
                let gauge = 1 + patch;
                let phys: [i64; 3] = std::array::from_fn(|a| {
                    gauge
                        * (i64::from(pick % 19) - 7
                            + i64::from(1 + seed % 9) * xyz[(a + rotation) % 3])
                });
                [phys[0], phys[1], phys[2], gauge]
            })
            .collect();
        parents.push(
            NurbsVolume::from_bezier(&BracketBlock {
                id: patch.to_string(),
                degrees: [1; 3],
                controls,
            })
            .unwrap(),
        );
    }
    let cut = Ratio::new(half_height.into(), full_height.into()).unwrap();
    let mut first = BoundaryRegion::whole(&parents[0], 0, true).unwrap();
    first.domain[1][1] = cut;
    let second = BoundaryRegion::whole(&parents[1], 0, false).unwrap();
    let mut boundary_regions = Vec::new();
    for (p, parent) in parents.iter().enumerate() {
        for axis in 0..3 {
            for upper in [false, true] {
                let mut region = BoundaryRegion::whole(parent, axis, upper).unwrap();
                if region == second {
                    continue;
                }
                if p == 0 && axis == 0 && upper {
                    region.domain[1][0] = cut;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region,
                    feature: "exterior".into(),
                    lineage: object([]),
                    metadata: object([]),
                });
            }
        }
    }
    NurbsBody {
        parents,
        boundary_regions,
        interfaces: vec![VolumeInterface {
            first,
            second,
            orientation: Orientation {
                swap: turn % 2 != 0,
                flip_first: turn == 1 || turn == 2,
                flip_second: turn == 2 || turn == 3,
            },
        }],
        embedded_edges: Vec::new(),
    }
}
#[test]
fn generated_subspan_partial_interfaces_couple_nine_oriented_trace_nodes() {
    for seed in 0..50 {
        let body = test_body(seed);
        let before = body.to_json();
        let space = build_certified(&body, 3).unwrap();
        assert_eq!(space.cells.len(), 3);
        assert!(space.cells.iter().all(|c| c.rails.is_empty()));
        assert_eq!(space.ndof, 63); // 3*27, minus 9 intra- and 9 inter-parent nodes.
        assert_eq!(before, body.to_json());
    }
}
#[test]
fn incorrect_geometry_and_uncovered_interface_are_refused() {
    let mut body = test_body(3);
    assert!(build_certified(&body, 2).is_err());
    let original = body.clone();
    body.parents[1].controls[0][1] += 1;
    assert!(build_certified(&body, 3).is_err());
    let mut gap = original;
    gap.interfaces[0].first.domain[1][1] = Ratio::new(1, 10).unwrap();
    assert!(build_certified(&gap, 3).is_err());
}
