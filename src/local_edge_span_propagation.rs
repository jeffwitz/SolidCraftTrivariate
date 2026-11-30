//! Local edge-span closure on an audited tensor-product block complex.
//!
//! This is deliberately a kernel-only adapter.  Exact face incidence supplies
//! the parameter maps, `mapped_cut_propagation` performs the homogeneous
//! subdivision, and the result is admitted only after the restrictions of
//! every original interface have been found again in the subdivided complex.
//! No recipe, block name, or geometric coordinate participates in admission.

use crate::bracket::BracketBlock;
use crate::incidence::{enumerate_faces, Interface};
use crate::mapped_cut_propagation::{
    propagate_exact_cuts, BoundaryChild, CutRequest, FaceMap, PropagatedPlan,
};
use std::collections::{BTreeMap, BTreeSet};

/// Refine a rational trace through the shared exact NURBS adapter.  The
/// public extractor performs all internal knot insertions with the private
/// `exact::nurbs::insert_knot` primitive; keeping this forwarding entry point
/// here avoids a second knot-insertion implementation in the edge-span path.
pub fn exact_trace_spans(
    degree: usize,
    knots: &[i64],
    controls: &[[i64; 3]],
) -> Result<Vec<crate::exact::nurbs::ExtractedBezierSpan>, crate::exact::nurbs::NurbsExtractionError>
{
    crate::exact::nurbs::extract_clamped_bezier(degree, knots, controls)
}

/// Build transport maps from the exact block-face incidence already present
/// in the base kernel.  This intentionally lives here rather than extending
/// `mapped_cut_propagation`, so the closure primitive remains unchanged.
fn face_maps_from_exact_incidence(blocks: &[BracketBlock]) -> Result<Vec<FaceMap>, &'static str> {
    let incidence = enumerate_faces(blocks)?;
    let indices: BTreeMap<_, _> = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| (block.id.as_str(), index))
        .collect();
    incidence
        .interfaces
        .into_iter()
        .map(|interface| {
            let a_block = *indices
                .get(interface.first.block.as_str())
                .ok_or("local_edge_span_incidence_block_missing")?;
            let b_block = *indices
                .get(interface.second.block.as_str())
                .ok_or("local_edge_span_incidence_block_missing")?;
            let b_tangent: Vec<_> = (0..3)
                .filter(|&axis| axis != interface.second.axis)
                .collect();
            let orientation = interface.orientation;
            let a_to_b = std::array::from_fn(|index| {
                let target = if orientation.swap { 1 - index } else { index };
                let reversed = if index == 0 {
                    orientation.flip_first
                } else {
                    orientation.flip_second
                };
                (b_tangent[target], reversed)
            });
            Ok(FaceMap {
                a_block,
                a_normal_axis: interface.first.axis,
                a_upper: interface.first.upper,
                b_block,
                b_normal_axis: interface.second.axis,
                b_upper: interface.second.upper,
                a_to_b,
                isoparametric_admitted: true,
                provenance: "exact_incidence_homogeneous_trace".into(),
            })
        })
        .collect()
}

/// A closure failure is kept distinct from a construction failure.  The
/// caller can therefore preserve the native operand without inspecting text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LocalEdgeSpanRefusal {
    EmptyInput,
    InvalidFaceMap { face: usize },
    OrientationNotAdmissible { face: usize },
    Propagation(&'static str),
    TraceRestriction { face: usize },
    TraceIncidence(&'static str),
}

/// Evidence produced after all requested cuts have been closed and checked.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalEdgeSpanCertificate {
    pub requested_cut_count: usize,
    pub propagated_cut_count: usize,
    pub child_count: usize,
    pub checked_interface_count: usize,
    pub checked_child_interface_count: usize,
}

/// Exact subdivision together with its independent post-subdivision trace
/// check.  `propagation` remains available to the construction stage; the
/// certificate is not a claim of geometric validity or positive Jacobian.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalEdgeSpanPlan {
    pub propagation: PropagatedPlan,
    pub certificate: LocalEdgeSpanCertificate,
}

/// Derive exact face maps from the audited block-face graph and close the
/// requested cuts.  The incidence audit is the source of orientation and
/// reparameterization; callers do not supply a guessed map.
pub fn close_local_edge_span(
    blocks: &[BracketBlock],
    requests: &[CutRequest],
    budget: usize,
) -> Result<LocalEdgeSpanPlan, LocalEdgeSpanRefusal> {
    if blocks.is_empty() || requests.is_empty() || budget == 0 {
        return Err(LocalEdgeSpanRefusal::EmptyInput);
    }
    let faces =
        face_maps_from_exact_incidence(blocks).map_err(LocalEdgeSpanRefusal::TraceIncidence)?;
    close_local_edge_span_with_faces(blocks, &faces, requests, budget)
}

/// Variant used by adapters that already possess an exact incidence graph.
/// It retains the same postcondition as [`close_local_edge_span`], and is
/// useful for testing that an altered orientation is refused before use.
pub fn close_local_edge_span_with_faces(
    blocks: &[BracketBlock],
    faces: &[FaceMap],
    requests: &[CutRequest],
    budget: usize,
) -> Result<LocalEdgeSpanPlan, LocalEdgeSpanRefusal> {
    if blocks.is_empty() || requests.is_empty() || budget == 0 {
        return Err(LocalEdgeSpanRefusal::EmptyInput);
    }
    validate_face_maps(faces, blocks.len())?;
    let propagation = propagate_exact_cuts(blocks, faces, requests, budget)
        .map_err(LocalEdgeSpanRefusal::Propagation)?;
    let checked_child_interface_count = verify_restricted_traces(faces, &propagation)?;
    Ok(LocalEdgeSpanPlan {
        certificate: LocalEdgeSpanCertificate {
            requested_cut_count: propagation.requested_cut_count,
            propagated_cut_count: propagation.propagated_cut_count,
            child_count: propagation.child_count,
            checked_interface_count: faces.len(),
            checked_child_interface_count,
        },
        propagation,
    })
}

fn validate_face_maps(faces: &[FaceMap], block_count: usize) -> Result<(), LocalEdgeSpanRefusal> {
    for (face_index, face) in faces.iter().enumerate() {
        if face.a_block >= block_count
            || face.b_block >= block_count
            || face.a_block == face.b_block
            || face.a_normal_axis > 2
            || face.b_normal_axis > 2
            || !face.isoparametric_admitted
        {
            return Err(if face.isoparametric_admitted {
                LocalEdgeSpanRefusal::InvalidFaceMap { face: face_index }
            } else {
                LocalEdgeSpanRefusal::OrientationNotAdmissible { face: face_index }
            });
        }
        let b_tangent: BTreeSet<_> = (0..3).filter(|&axis| axis != face.b_normal_axis).collect();
        let mapped: BTreeSet<_> = face.a_to_b.iter().map(|&(axis, _)| axis).collect();
        if mapped != b_tangent
            || face
                .a_to_b
                .iter()
                .any(|&(axis, _)| axis == face.b_normal_axis)
        {
            return Err(LocalEdgeSpanRefusal::InvalidFaceMap { face: face_index });
        }
    }
    Ok(())
}

fn verify_restricted_traces(
    faces: &[FaceMap],
    plan: &PropagatedPlan,
) -> Result<usize, LocalEdgeSpanRefusal> {
    let closed = enumerate_faces(&plan.blocks).map_err(LocalEdgeSpanRefusal::TraceIncidence)?;
    let child_ids: BTreeMap<_, _> = plan
        .blocks
        .iter()
        .enumerate()
        .map(|(index, block)| (block.id.as_str(), index))
        .collect();
    let mut checked = 0;
    for (face_index, face) in faces.iter().enumerate() {
        let a_boundary =
            boundary_children_for(plan, face.a_block, face.a_normal_axis, face.a_upper);
        let b_boundary =
            boundary_children_for(plan, face.b_block, face.b_normal_axis, face.b_upper);
        if a_boundary.is_empty() || b_boundary.is_empty() || a_boundary.len() != b_boundary.len() {
            return Err(LocalEdgeSpanRefusal::TraceRestriction { face: face_index });
        }
        let a_set: BTreeSet<_> = a_boundary.iter().map(|child| child.child_block).collect();
        let b_set: BTreeSet<_> = b_boundary.iter().map(|child| child.child_block).collect();
        let mut matched_a = BTreeSet::new();
        let mut matched_b = BTreeSet::new();
        for interface in &closed.interfaces {
            let Some((a_side, b_side)) =
                orient_child_interface(interface, &child_ids, &a_set, &b_set)
            else {
                continue;
            };
            if a_side.axis != face.a_normal_axis
                || a_side.upper != face.a_upper
                || b_side.axis != face.b_normal_axis
                || b_side.upper != face.b_upper
            {
                continue;
            }
            let a_child = *child_ids
                .get(a_side.block.as_str())
                .ok_or(LocalEdgeSpanRefusal::TraceRestriction { face: face_index })?;
            let b_child = *child_ids
                .get(b_side.block.as_str())
                .ok_or(LocalEdgeSpanRefusal::TraceRestriction { face: face_index })?;
            if !a_set.contains(&a_child) || !b_set.contains(&b_child) {
                continue;
            }
            if !orientation_matches(interface, face, a_side.block == interface.first.block) {
                return Err(LocalEdgeSpanRefusal::TraceRestriction { face: face_index });
            }
            matched_a.insert(a_child);
            matched_b.insert(b_child);
            checked += 1;
        }
        if matched_a != a_set || matched_b != b_set {
            return Err(LocalEdgeSpanRefusal::TraceRestriction { face: face_index });
        }
    }
    Ok(checked)
}

fn boundary_children_for(
    plan: &PropagatedPlan,
    source_block: usize,
    axis: usize,
    upper: bool,
) -> Vec<&BoundaryChild> {
    plan.boundary_children
        .iter()
        .filter(|child| {
            child.source_block == source_block && child.axis == axis && child.upper == upper
        })
        .collect()
}

fn orient_child_interface<'a>(
    interface: &'a Interface,
    child_ids: &BTreeMap<&str, usize>,
    a_set: &BTreeSet<usize>,
    b_set: &BTreeSet<usize>,
) -> Option<(
    &'a crate::incidence::BlockSide,
    &'a crate::incidence::BlockSide,
)> {
    let first = *child_ids.get(interface.first.block.as_str())?;
    let second = *child_ids.get(interface.second.block.as_str())?;
    if a_set.contains(&first) && b_set.contains(&second) {
        Some((&interface.first, &interface.second))
    } else if a_set.contains(&second) && b_set.contains(&first) {
        Some((&interface.second, &interface.first))
    } else {
        None
    }
}

fn orientation_matches(interface: &Interface, face: &FaceMap, first_is_a: bool) -> bool {
    let expected = if first_is_a {
        face.a_to_b
    } else {
        inverse_axis_map(face)
    };
    let actual = interface_orientation(interface);
    actual == expected
}

fn interface_orientation(interface: &Interface) -> [(usize, bool); 2] {
    let tangent: Vec<_> = (0..3)
        .filter(|&axis| axis != interface.second.axis)
        .collect();
    std::array::from_fn(|index| {
        let target = if interface.orientation.swap {
            1 - index
        } else {
            index
        };
        let reversed = if index == 0 {
            interface.orientation.flip_first
        } else {
            interface.orientation.flip_second
        };
        (tangent[target], reversed)
    })
}

fn inverse_axis_map(face: &FaceMap) -> [(usize, bool); 2] {
    let a_tangent: Vec<_> = (0..3).filter(|&axis| axis != face.a_normal_axis).collect();
    let b_tangent: Vec<_> = (0..3).filter(|&axis| axis != face.b_normal_axis).collect();
    let mut inverse = [(0, false); 2];
    for (a_index, &(b_axis, reversed)) in face.a_to_b.iter().enumerate() {
        let b_index = b_tangent
            .iter()
            .position(|&axis| axis == b_axis)
            .unwrap_or(2);
        if b_index < 2 {
            inverse[b_index] = (a_tangent[a_index], reversed);
        }
    }
    inverse
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mapped_cut_propagation::{CutParameter, FaceMap};

    fn adjacent_blocks() -> Vec<BracketBlock> {
        let left = (0_i64..=1)
            .flat_map(|i| (0..=1).flat_map(move |j| (0..=1).map(move |k| [i, j, k, 1])))
            .collect();
        let right = (0_i64..=1)
            .flat_map(|i| (0..=1).flat_map(move |j| (0..=1).map(move |k| [i + 1, j, k, 1])))
            .collect();
        vec![
            BracketBlock {
                id: "left".into(),
                degrees: [1, 1, 1],
                controls: left,
            },
            BracketBlock {
                id: "right".into(),
                degrees: [1, 1, 1],
                controls: right,
            },
        ]
    }

    fn permuted_chain() -> Vec<BracketBlock> {
        let first = (0_i64..=1)
            .flat_map(|i| (0_i64..=1).flat_map(move |j| (0_i64..=1).map(move |k| [i, j, k, 1])))
            .collect();
        // The first interface reverses the second tangential coordinate and
        // swaps the two tangential axes.  The second block is not selected by
        // a name: these controls merely realize a conforming map.
        let second = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| (0_i64..=1).map(move |k| [1 + i, 1 - k, j, 1]))
            })
            .collect();
        // The second interface swaps the tangential axes and reverses the
        // coordinate represented by the second block's axis two.
        let third = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| (0_i64..=1).map(move |k| [1 + j, i, 1 + k, 1]))
            })
            .collect();
        vec![
            BracketBlock {
                id: "first".into(),
                degrees: [1, 1, 1],
                controls: first,
            },
            BracketBlock {
                id: "second".into(),
                degrees: [1, 1, 1],
                controls: second,
            },
            BracketBlock {
                id: "third".into(),
                degrees: [1, 1, 1],
                controls: third,
            },
        ]
    }

    fn collapsed_corner_with_neighbors() -> Vec<BracketBlock> {
        fn block(id: &str, f: impl Fn(i64, i64, i64) -> [i64; 4]) -> BracketBlock {
            let mut controls = Vec::new();
            for i in 0..=1 {
                for j in 0..=1 {
                    for k in 0..=1 {
                        controls.push(f(i, j, k));
                    }
                }
            }
            BracketBlock {
                id: id.into(),
                degrees: [1, 1, 1],
                controls,
            }
        }
        let [t1, t2] = crate::edge_ops::local_edge_span::corner::prepare_convex_corner(
            [[0, 0], [0, 2], [2, 2], [2, 0]],
            1,
            0,
            ["t1".into(), "t2".into()],
        )
        .unwrap();
        vec![
            t1,
            t2,
            block("neighbor-b", |i, j, k| [-2 * i, 2 * j, 1 - k, 1]),
            block("neighbor-d", |i, j, k| [2 - 2 * i, -2 + 2 * j, 1 - k, 1]),
        ]
    }

    #[test]
    fn exact_incidence_closure_rechecks_each_restricted_trace() {
        let blocks = adjacent_blocks();
        let request = CutRequest {
            block: 0,
            axis: 1,
            parameter: CutParameter::new(1, 3).unwrap(),
            provenance: "local-span".into(),
        };
        let plan = close_local_edge_span(&blocks, &[request], 8).unwrap();
        assert_eq!(plan.certificate.checked_interface_count, 1);
        assert_eq!(plan.certificate.checked_child_interface_count, 2);
        assert_eq!(plan.certificate.child_count, 4);
    }

    #[test]
    fn closure_rechecks_interfaces_around_collapsed_corner_children() {
        let blocks = collapsed_corner_with_neighbors();
        let incidence = enumerate_faces(&blocks).unwrap();
        assert_eq!(incidence.collapsed.len(), 2);
        assert_eq!(incidence.interfaces.len(), 3);
        let plan = close_local_edge_span(
            &blocks,
            &[CutRequest {
                block: 0,
                axis: 2,
                parameter: CutParameter::new(1, 2).unwrap(),
                provenance: "collapsed-corner-subdivision".into(),
            }],
            32,
        )
        .unwrap();
        assert_eq!(plan.certificate.checked_interface_count, 3);
        assert_eq!(plan.certificate.checked_child_interface_count, 6);
        assert_eq!(
            enumerate_faces(&plan.propagation.blocks)
                .unwrap()
                .collapsed
                .len(),
            4
        );
    }

    #[test]
    fn exact_trace_spans_use_shared_knot_insertion() {
        let spans = exact_trace_spans(
            2,
            &[0, 0, 0, 1, 2, 2, 2],
            &[[0, 0, 1], [1, 0, 1], [2, 1, 1], [3, 1, 1]],
        )
        .unwrap();
        assert_eq!(spans.len(), 2);
        assert_eq!(spans[0].interval, [0, 1]);
        assert_eq!(spans[1].interval, [1, 2]);
        assert!(spans
            .iter()
            .flat_map(|span| span.controls.iter())
            .all(|point| point[2] > 0));
    }

    #[test]
    fn non_admitted_orientation_is_refused_atomically() {
        let blocks = adjacent_blocks();
        let face = FaceMap {
            a_block: 0,
            a_normal_axis: 0,
            a_upper: true,
            b_block: 1,
            b_normal_axis: 0,
            b_upper: false,
            a_to_b: [(1, false), (2, false)],
            isoparametric_admitted: false,
            provenance: "unqualified".into(),
        };
        let result = close_local_edge_span_with_faces(
            &blocks,
            &[face],
            &[CutRequest {
                block: 0,
                axis: 1,
                parameter: CutParameter::new(1, 2).unwrap(),
                provenance: "local-span".into(),
            }],
            8,
        );
        assert_eq!(
            result,
            Err(LocalEdgeSpanRefusal::OrientationNotAdmissible { face: 0 })
        );
    }

    #[test]
    fn closure_relays_a_cut_across_two_swapped_and_reversed_faces() {
        let blocks = permuted_chain();
        let faces = [
            FaceMap {
                a_block: 0,
                a_normal_axis: 0,
                a_upper: true,
                b_block: 1,
                b_normal_axis: 0,
                b_upper: false,
                a_to_b: [(2, true), (1, false)],
                isoparametric_admitted: true,
                provenance: "exact test incidence".into(),
            },
            FaceMap {
                a_block: 1,
                a_normal_axis: 1,
                a_upper: true,
                b_block: 2,
                b_normal_axis: 2,
                b_upper: false,
                a_to_b: [(1, false), (0, true)],
                isoparametric_admitted: true,
                provenance: "exact test incidence".into(),
            },
        ];
        let plan = close_local_edge_span_with_faces(
            &blocks,
            &faces,
            &[CutRequest {
                block: 0,
                axis: 1,
                parameter: CutParameter::new(1, 3).unwrap(),
                provenance: "local span".into(),
            }],
            12,
        )
        .unwrap();
        assert_eq!(plan.certificate.propagated_cut_count, 3);
        assert_eq!(plan.certificate.checked_interface_count, 2);
        assert_eq!(plan.certificate.checked_child_interface_count, 4);
        assert!(plan.propagation.cuts.iter().any(|cut| {
            cut.block == 1 && cut.axis == 2 && cut.parameter == CutParameter::new(2, 3).unwrap()
        }));
        assert!(plan.propagation.cuts.iter().any(|cut| {
            cut.block == 2 && cut.axis == 0 && cut.parameter == CutParameter::new(1, 3).unwrap()
        }));
    }
}
