//! Whole-section certificates for conforming rounded planar Bezier blocks.
//!
//! The caller supplies only the block list. This module derives shared sides,
//! connectedness and the oriented exterior boundary before returning a
//! certificate; no contour or adjacency claims are accepted from the caller.

use crate::curved_skeleton::{self, Loop, Span};
use crate::exact::tensor_jacobian::planar_orientation::{
    certify_positive_orientation_rational, PlanarOrientationError,
};
use crate::exact::tensor_jacobian::rounded_boundary::RoundedBoundaryError;
use num_rational::BigRational;
use num_traits::{Signed, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

type Q = BigRational;
pub type HomogeneousPlanarControl = [BigRational; 3];
type Control = HomogeneousPlanarControl;
type SideKey = Vec<Control>;
type EndpointKey = [Q; 2];

const MAX_BLOCK_CONTROL_COUNT: usize = 1_000_000;
const LOCAL_PROOF_NODES: usize = 4_096;
const LOCAL_PROOF_DEPTH: usize = 12;

/// A rounded rational tensor-product Bezier patch in a plane.
///
/// Controls are homogeneous `(X,Y,W)` values, flattened with `v` varying
/// fastest. Blocks must have positive degree in both directions and positive
/// weights. Adjacent blocks must share a complete side with identical rational
/// control points and weights up to one common positive homogeneous scale.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RoundedPlanarBlock {
    pub degrees: [usize; 2],
    pub controls: Vec<HomogeneousPlanarControl>,
}

/// Why a whole-section certificate could not be established.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RoundedPlanarSectionError {
    EmptySection,
    InvalidBlock { block: usize },
    DuplicateBlock { first: usize, duplicate: usize },
    BlockOrientationNotCertified { block: usize },
    ProofBudgetExceeded { block: usize },
    SideUsedMoreThanTwice,
    SharedSideHasSameDirection,
    DisconnectedComponents { count: usize },
    NonManifoldBoundary,
    MissingOuterBoundary,
    MultipleOuterBoundaries,
    BoundaryNotCertified(&'static str),
}

impl fmt::Display for RoundedPlanarSectionError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySection => formatter.write_str("section has no blocks"),
            Self::InvalidBlock { block } => write!(formatter, "block {block} is malformed"),
            Self::DuplicateBlock { first, duplicate } => {
                write!(formatter, "block {duplicate} duplicates block {first}")
            }
            Self::BlockOrientationNotCertified { block } => {
                write!(
                    formatter,
                    "block {block} has no strict positive-Jacobian proof"
                )
            }
            Self::ProofBudgetExceeded { block } => {
                write!(
                    formatter,
                    "block {block} orientation proof budget was exhausted"
                )
            }
            Self::SideUsedMoreThanTwice => {
                formatter.write_str("a complete block side is incident to more than two blocks")
            }
            Self::SharedSideHasSameDirection => {
                formatter.write_str("a shared block side is not oppositely oriented")
            }
            Self::DisconnectedComponents { count } => {
                write!(
                    formatter,
                    "section has {count} disconnected block components"
                )
            }
            Self::NonManifoldBoundary => {
                formatter.write_str("free block sides do not form disjoint closed contours")
            }
            Self::MissingOuterBoundary => formatter.write_str("section has no outer boundary"),
            Self::MultipleOuterBoundaries => {
                formatter.write_str("section has more than one outer boundary")
            }
            Self::BoundaryNotCertified(reason) => {
                write!(formatter, "section boundary was not certified: {reason}")
            }
        }
    }
}

impl std::error::Error for RoundedPlanarSectionError {}

/// Summary of the exact global proof and a diagnostic block-shape metric.
#[derive(Clone, Debug, PartialEq)]
pub struct RoundedPlanarSectionCertificate {
    pub block_count: usize,
    pub boundary_loop_count: usize,
    pub hole_count: usize,
    /// Maximum ratio of longest to shortest side control-polygon length within
    /// any block. This floating-point diagnostic is never used for admission.
    pub maximum_control_polygon_aspect_ratio: f64,
}

#[derive(Clone)]
struct BoundaryEdge {
    block: usize,
    side: usize,
    controls: Vec<Control>,
}

#[derive(Clone, Copy)]
struct EdgeIncidence {
    block: usize,
    canonical_forward: bool,
    edge_index: usize,
}

/// Certify that the supplied blocks form one non-overlapping planar section.
///
/// Every block receives an exact strict positive-Jacobian proof. The function
/// then derives complete-side incidence, checks that the block graph is
/// connected, builds all free-edge contours, and proves one simple outer loop
/// with disjoint strictly nested holes. No caller-supplied contour, adjacency,
/// or material-coverage assertion is trusted.
pub fn certify_rounded_planar_section(
    blocks: &[RoundedPlanarBlock],
) -> Result<RoundedPlanarSectionCertificate, RoundedPlanarSectionError> {
    if blocks.is_empty() {
        return Err(RoundedPlanarSectionError::EmptySection);
    }
    certify_no_duplicate_blocks(blocks)?;
    for (index, block) in blocks.iter().enumerate() {
        validate_block_shape(index, block)?;
        match certify_positive_orientation_rational(
            block.degrees,
            &block.controls,
            LOCAL_PROOF_NODES,
            LOCAL_PROOF_DEPTH,
        ) {
            Ok(_) => {}
            Err(PlanarOrientationError::BudgetExceeded) => {
                return Err(RoundedPlanarSectionError::ProofBudgetExceeded { block: index })
            }
            Err(PlanarOrientationError::InvalidNet | PlanarOrientationError::NonPositive) => {
                return Err(RoundedPlanarSectionError::BlockOrientationNotCertified {
                    block: index,
                })
            }
        }
    }
    let (boundary_edges, components) = derive_side_incidence(blocks)?;
    if components != 1 {
        return Err(RoundedPlanarSectionError::DisconnectedComponents { count: components });
    }
    let contours = assemble_boundary_contours(boundary_edges)?;
    let (outer, holes) = classify_contours(contours)?;
    let boundary =
        crate::exact::tensor_jacobian::rounded_boundary::certify_region_boundaries(outer, holes)
            .map_err(|error| match error {
                RoundedBoundaryError::BoundaryNotCertified(message) => {
                    RoundedPlanarSectionError::BoundaryNotCertified(message)
                }
                RoundedBoundaryError::ProofBudgetExceeded => {
                    RoundedPlanarSectionError::BoundaryNotCertified(
                        "boundary proof budget exhausted",
                    )
                }
                _ => {
                    RoundedPlanarSectionError::BoundaryNotCertified("derived contour proof failed")
                }
            })?;
    Ok(RoundedPlanarSectionCertificate {
        block_count: blocks.len(),
        boundary_loop_count: boundary.contour_count,
        hole_count: boundary.contour_count - 1,
        maximum_control_polygon_aspect_ratio: maximum_aspect_ratio(blocks),
    })
}

fn validate_block_shape(
    index: usize,
    block: &RoundedPlanarBlock,
) -> Result<(), RoundedPlanarSectionError> {
    let [degree_u, degree_v] = block.degrees;
    let expected = degree_u
        .checked_add(1)
        .and_then(|u| degree_v.checked_add(1).and_then(|v| u.checked_mul(v)))
        .filter(|count| *count <= MAX_BLOCK_CONTROL_COUNT);
    if degree_u == 0
        || degree_v == 0
        || expected != Some(block.controls.len())
        || block.controls.iter().any(|point| !point[2].is_positive())
    {
        return Err(RoundedPlanarSectionError::InvalidBlock { block: index });
    }
    Ok(())
}

fn certify_no_duplicate_blocks(
    blocks: &[RoundedPlanarBlock],
) -> Result<(), RoundedPlanarSectionError> {
    let mut seen: BTreeMap<([usize; 2], Vec<Control>), usize> = BTreeMap::new();
    for (index, block) in blocks.iter().enumerate() {
        if block.controls.is_empty() || !block.controls[0][2].is_positive() {
            continue;
        }
        let signature = normalize_controls(&block.controls)
            .map_err(|_| RoundedPlanarSectionError::InvalidBlock { block: index })?;
        if let Some(first) = seen.insert((block.degrees, signature), index) {
            return Err(RoundedPlanarSectionError::DuplicateBlock {
                first,
                duplicate: index,
            });
        }
    }
    Ok(())
}

fn derive_side_incidence(
    blocks: &[RoundedPlanarBlock],
) -> Result<(Vec<BoundaryEdge>, usize), RoundedPlanarSectionError> {
    let mut incidence: BTreeMap<SideKey, Vec<EdgeIncidence>> = BTreeMap::new();
    let mut edges = Vec::new();
    let mut disjoint_set = DisjointSet::new(blocks.len());
    for (block_index, block) in blocks.iter().enumerate() {
        for (side_index, controls) in block_sides(block).into_iter().enumerate() {
            let (key, canonical_forward) = canonical_side(&controls)
                .map_err(|_| RoundedPlanarSectionError::InvalidBlock { block: block_index })?;
            let edge_index = edges.len();
            edges.push(BoundaryEdge {
                block: block_index,
                side: side_index,
                controls,
            });
            let uses = incidence.entry(key).or_default();
            if uses.len() >= 2 {
                return Err(RoundedPlanarSectionError::SideUsedMoreThanTwice);
            }
            if let Some(first) = uses.first() {
                if first.canonical_forward == canonical_forward {
                    return Err(RoundedPlanarSectionError::SharedSideHasSameDirection);
                }
                disjoint_set.union(first.block, block_index);
            }
            uses.push(EdgeIncidence {
                block: block_index,
                canonical_forward,
                edge_index,
            });
        }
    }
    let boundary_edges = incidence
        .values()
        .filter(|uses| uses.len() == 1)
        .map(|uses| edges[uses[0].edge_index].clone())
        .collect();
    Ok((boundary_edges, disjoint_set.component_count()))
}

fn block_sides(block: &RoundedPlanarBlock) -> [Vec<Control>; 4] {
    let [degree_u, degree_v] = block.degrees;
    let stride = degree_v + 1;
    let bottom = (0..=degree_u)
        .map(|u| block.controls[u * stride].clone())
        .collect();
    let right = (0..=degree_v)
        .map(|v| block.controls[degree_u * stride + v].clone())
        .collect();
    let top = (0..=degree_u)
        .rev()
        .map(|u| block.controls[u * stride + degree_v].clone())
        .collect();
    let left = (0..=degree_v)
        .rev()
        .map(|v| block.controls[v].clone())
        .collect();
    [bottom, right, top, left]
}

fn canonical_side(controls: &[Control]) -> Result<(SideKey, bool), ()> {
    let forward = normalize_controls(controls)?;
    let reversed = controls.iter().cloned().rev().collect::<Vec<_>>();
    let backward = normalize_controls(&reversed)?;
    match forward.cmp(&backward) {
        std::cmp::Ordering::Less => Ok((forward, true)),
        std::cmp::Ordering::Greater => Ok((backward, false)),
        std::cmp::Ordering::Equal => Err(()),
    }
}

fn normalize_controls(controls: &[Control]) -> Result<Vec<Control>, ()> {
    let first_weight = controls.first().ok_or(())?[2].clone();
    if !first_weight.is_positive() {
        return Err(());
    }
    Ok(controls
        .iter()
        .map(|point| {
            [
                &point[0] / &first_weight,
                &point[1] / &first_weight,
                &point[2] / &first_weight,
            ]
        })
        .collect())
}

fn endpoint_key(point: &Control) -> Result<EndpointKey, RoundedPlanarSectionError> {
    if !point[2].is_positive() {
        return Err(RoundedPlanarSectionError::NonManifoldBoundary);
    }
    Ok([&point[0] / &point[2], &point[1] / &point[2]])
}

fn assemble_boundary_contours(
    edges: Vec<BoundaryEdge>,
) -> Result<Vec<Loop>, RoundedPlanarSectionError> {
    if edges.is_empty() {
        return Err(RoundedPlanarSectionError::MissingOuterBoundary);
    }
    let mut outgoing: BTreeMap<EndpointKey, Vec<usize>> = BTreeMap::new();
    let mut incoming: BTreeMap<EndpointKey, usize> = BTreeMap::new();
    for (index, edge) in edges.iter().enumerate() {
        let start = edge
            .controls
            .first()
            .ok_or(RoundedPlanarSectionError::NonManifoldBoundary)?;
        let end = edge
            .controls
            .last()
            .ok_or(RoundedPlanarSectionError::NonManifoldBoundary)?;
        outgoing
            .entry(endpoint_key(start)?)
            .or_default()
            .push(index);
        *incoming.entry(endpoint_key(end)?).or_default() += 1;
    }
    if outgoing.values().any(|uses| uses.len() != 1)
        || outgoing.keys().any(|point| incoming.get(point) != Some(&1))
        || incoming.keys().any(|point| !outgoing.contains_key(point))
    {
        return Err(RoundedPlanarSectionError::NonManifoldBoundary);
    }
    let mut used = vec![false; edges.len()];
    let mut contours = Vec::new();
    for seed in 0..edges.len() {
        if used[seed] {
            continue;
        }
        let start = endpoint_key(&edges[seed].controls[0])?;
        let mut current = seed;
        let mut spans = Vec::new();
        loop {
            if used[current] {
                return Err(RoundedPlanarSectionError::NonManifoldBoundary);
            }
            used[current] = true;
            let edge = &edges[current];
            spans.push(Span {
                entity_id: format!("block-{}-side-{}", edge.block, edge.side),
                source: None,
                controls: edge.controls.clone(),
                exact_line: edge.controls.len() == 2,
                corner_profile: false,
            });
            let end = endpoint_key(
                edge.controls
                    .last()
                    .ok_or(RoundedPlanarSectionError::NonManifoldBoundary)?,
            )?;
            if end == start {
                break;
            }
            current = *outgoing
                .get(&end)
                .and_then(|uses| uses.first())
                .ok_or(RoundedPlanarSectionError::NonManifoldBoundary)?;
        }
        contours.push(Loop {
            recipe_id: format!("section-boundary-{}", contours.len()),
            spans,
        });
    }
    Ok(contours)
}

fn classify_contours(contours: Vec<Loop>) -> Result<(Loop, Vec<Loop>), RoundedPlanarSectionError> {
    let mut outer = None;
    let mut holes = Vec::new();
    for contour in contours {
        match curved_skeleton::loop_orientation(&contour.spans).cmp(&Q::zero()) {
            std::cmp::Ordering::Greater if outer.is_none() => outer = Some(contour),
            std::cmp::Ordering::Greater => {
                return Err(RoundedPlanarSectionError::MultipleOuterBoundaries)
            }
            std::cmp::Ordering::Less => holes.push(contour),
            std::cmp::Ordering::Equal => {
                return Err(RoundedPlanarSectionError::NonManifoldBoundary)
            }
        }
    }
    outer
        .map(|outer| (outer, holes))
        .ok_or(RoundedPlanarSectionError::MissingOuterBoundary)
}

fn maximum_aspect_ratio(blocks: &[RoundedPlanarBlock]) -> f64 {
    blocks
        .iter()
        .map(|block| {
            let lengths = block_sides(block)
                .iter()
                .map(|side| control_polygon_length(side))
                .collect::<Vec<_>>();
            let longest = lengths.iter().copied().fold(0.0_f64, f64::max);
            let shortest = lengths.iter().copied().fold(f64::INFINITY, f64::min);
            if longest.is_infinite() || shortest == 0.0 {
                f64::INFINITY
            } else if shortest > 0.0 {
                longest / shortest
            } else {
                f64::INFINITY
            }
        })
        .fold(0.0_f64, f64::max)
}

fn control_polygon_length(controls: &[Control]) -> f64 {
    controls
        .windows(2)
        .map(|pair| {
            let x0 = &pair[0][0] / &pair[0][2];
            let y0 = &pair[0][1] / &pair[0][2];
            let x1 = &pair[1][0] / &pair[1][2];
            let y1 = &pair[1][1] / &pair[1][2];
            let dx = (&x1 - x0).to_f64().unwrap_or(f64::INFINITY);
            let dy = (&y1 - y0).to_f64().unwrap_or(f64::INFINITY);
            dx.hypot(dy)
        })
        .sum()
}

struct DisjointSet {
    parents: Vec<usize>,
    ranks: Vec<u8>,
}

impl DisjointSet {
    fn new(count: usize) -> Self {
        Self {
            parents: (0..count).collect(),
            ranks: vec![0; count],
        }
    }

    fn find(&mut self, value: usize) -> usize {
        if self.parents[value] != value {
            let root = self.find(self.parents[value]);
            self.parents[value] = root;
        }
        self.parents[value]
    }

    fn union(&mut self, left: usize, right: usize) {
        let mut left_root = self.find(left);
        let mut right_root = self.find(right);
        if left_root == right_root {
            return;
        }
        if self.ranks[left_root] < self.ranks[right_root] {
            std::mem::swap(&mut left_root, &mut right_root);
        }
        self.parents[right_root] = left_root;
        if self.ranks[left_root] == self.ranks[right_root] {
            self.ranks[left_root] += 1;
        }
    }

    fn component_count(&mut self) -> usize {
        (0..self.parents.len())
            .map(|index| self.find(index))
            .collect::<BTreeSet<_>>()
            .len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(value: i64) -> Q {
        Q::from_integer(value.into())
    }

    fn rectangle(x0: i64, x1: i64, y0: i64, y1: i64, gauge: i64) -> RoundedPlanarBlock {
        let scale = q(gauge);
        let mut controls = Vec::new();
        for x in [x0, x1] {
            for y in [y0, y1] {
                controls.push([q(x) * &scale, q(y) * &scale, scale.clone()]);
            }
        }
        RoundedPlanarBlock {
            degrees: [1, 1],
            controls,
        }
    }

    fn grid(width: usize, height: usize, removed: &[(usize, usize)]) -> Vec<RoundedPlanarBlock> {
        let mut blocks = Vec::new();
        for x in 0..width {
            for y in 0..height {
                if removed.contains(&(x, y)) {
                    continue;
                }
                let gauge = ((x + 2 * y) % 5 + 1) as i64;
                blocks.push(rectangle(
                    x as i64,
                    x as i64 + 1,
                    y as i64,
                    y as i64 + 1,
                    gauge,
                ));
            }
        }
        blocks
    }

    fn curved_pair(curvature: Q) -> Vec<RoundedPlanarBlock> {
        let half = Q::new(1.into(), 2.into());
        let unit = q(1);
        let u_controls = [q(0), half.clone(), unit.clone()];
        let v_controls = [q(0), half.clone(), unit];
        let edge_shape = [q(0), half, q(0)];
        let mut whole = Vec::with_capacity(9);
        for (u_index, u) in u_controls.iter().enumerate() {
            for (v_index, v) in v_controls.iter().enumerate() {
                let bulge = &curvature * &edge_shape[u_index] * &edge_shape[v_index];
                whole.push([u.clone(), v + bulge, q(1)]);
            }
        }

        let mut left = vec![[q(0), q(0), q(0)]; 9];
        let mut right = vec![[q(0), q(0), q(0)]; 9];
        for v in 0..3 {
            let first = &whole[v];
            let middle = &whole[3 + v];
            let last = &whole[6 + v];
            let first_level_left = average_controls(first, middle);
            let first_level_right = average_controls(middle, last);
            let split = average_controls(&first_level_left, &first_level_right);
            left[v] = first.clone();
            left[3 + v] = first_level_left;
            left[6 + v] = split.clone();
            right[v] = split;
            right[3 + v] = first_level_right;
            right[6 + v] = last.clone();
        }

        [left, right]
            .into_iter()
            .map(|controls| RoundedPlanarBlock {
                degrees: [2, 2],
                controls,
            })
            .collect()
    }

    fn average_controls(left: &Control, right: &Control) -> Control {
        std::array::from_fn(|component| (&left[component] + &right[component]) / q(2))
    }

    fn transform(blocks: &mut [RoundedPlanarBlock], scale: &Q, translation: &[Q; 2], turns: usize) {
        for block in blocks {
            for point in &mut block.controls {
                let x = &point[0] / &point[2];
                let y = &point[1] / &point[2];
                let (x, y) = match turns % 4 {
                    0 => (x, y),
                    1 => (-y, x),
                    2 => (-x, -y),
                    _ => (y, -x),
                };
                point[0] = (&x * scale + &translation[0]) * &point[2];
                point[1] = (&y * scale + &translation[1]) * &point[2];
            }
        }
    }

    #[test]
    fn fifty_generated_conforming_sections_pass_pose_and_scale_variants() {
        for seed in 0..50_usize {
            let width = seed % 3 + 1;
            let height = seed / 3 % 3 + 1;
            let mut blocks = grid(width, height, &[]);
            let scale = Q::new((seed % 11 + 1).into(), (seed % 7 + 1).into());
            let translation = [q(seed as i64 * 101), q(-(seed as i64) * 73)];
            transform(&mut blocks, &scale, &translation, seed);
            let source = blocks.clone();
            let certificate = certify_rounded_planar_section(&blocks)
                .unwrap_or_else(|error| panic!("seed {seed}: {error}"));
            let baseline = certify_rounded_planar_section(&grid(width, height, &[])).unwrap();
            assert_eq!(blocks, source);
            assert_eq!(certificate.block_count, width * height);
            assert_eq!(certificate.boundary_loop_count, 1);
            assert_eq!(certificate.hole_count, 0);
            assert!(
                (certificate.maximum_control_polygon_aspect_ratio
                    - baseline.maximum_control_polygon_aspect_ratio)
                    .abs()
                    < 1e-12
            );
        }
    }

    #[test]
    fn fifty_generated_curved_interfaces_pass_pose_and_scale_variants() {
        for seed in 1..=50_i64 {
            let curvature = Q::new(seed.into(), 100.into());
            let mut blocks = curved_pair(curvature.clone());
            let scale = Q::new((seed % 13 + 1).into(), (seed % 9 + 1).into());
            let translation = [q(seed * 19), q(-seed * 23)];
            transform(&mut blocks, &scale, &translation, seed as usize);
            let certificate = certify_rounded_planar_section(&blocks)
                .unwrap_or_else(|error| panic!("curvature {curvature}: {error}"));
            let baseline = certify_rounded_planar_section(&curved_pair(curvature)).unwrap();
            assert_eq!(certificate.block_count, 2);
            assert_eq!(certificate.boundary_loop_count, 1);
            assert_eq!(certificate.hole_count, 0);
            assert!(
                (certificate.maximum_control_polygon_aspect_ratio
                    - baseline.maximum_control_polygon_aspect_ratio)
                    .abs()
                    < 1e-12
            );
        }
    }

    #[test]
    fn a_connected_ring_is_certified_with_one_derived_hole() {
        for turns in 0..4 {
            let mut blocks = grid(3, 3, &[(1, 1)]);
            transform(
                &mut blocks,
                &Q::new(3.into(), 2.into()),
                &[q(17), q(-9)],
                turns,
            );
            let certificate = certify_rounded_planar_section(&blocks).unwrap();
            assert_eq!(certificate.block_count, 8);
            assert_eq!(certificate.boundary_loop_count, 2);
            assert_eq!(certificate.hole_count, 1);
        }
    }

    #[test]
    fn duplicate_blocks_are_refused() {
        let block = rectangle(0, 1, 0, 1, 1);
        let duplicate = [block.clone(), block];
        assert_refuses_under_poses(&duplicate);
        assert!(matches!(
            certify_rounded_planar_section(&duplicate),
            Err(RoundedPlanarSectionError::DuplicateBlock { .. })
        ));
    }

    #[test]
    fn separated_and_overlapping_groups_are_refused() {
        let separated = [rectangle(0, 1, 0, 1, 1), rectangle(3, 4, 0, 1, 1)];
        assert_refuses_under_poses(&separated);
        assert!(matches!(
            certify_rounded_planar_section(&separated),
            Err(RoundedPlanarSectionError::DisconnectedComponents { count: 2 })
        ));

        let overlapping = [rectangle(0, 2, 0, 2, 1), rectangle(1, 3, 1, 3, 1)];
        assert_refuses_under_poses(&overlapping);
    }

    #[test]
    fn a_one_unit_shared_side_gap_is_refused() {
        let blocks = [rectangle(0, 1, 0, 1, 1), rectangle(2, 3, 0, 1, 1)];
        assert_refuses_under_poses(&blocks);
        assert!(matches!(
            certify_rounded_planar_section(&blocks),
            Err(RoundedPlanarSectionError::DisconnectedComponents { count: 2 })
        ));
    }

    #[test]
    fn a_shared_curve_with_one_control_unit_of_difference_is_refused() {
        let quadratic_rectangle = |x0: i64, x1: i64| {
            let mut controls = Vec::new();
            for x in [x0, x1] {
                for y in [q(0), Q::new(1.into(), 2.into()), q(1)] {
                    controls.push([q(x), y, q(1)]);
                }
            }
            RoundedPlanarBlock {
                degrees: [1, 2],
                controls,
            }
        };
        let left = quadratic_rectangle(0, 1);
        let mut right = quadratic_rectangle(1, 2);
        right.controls[1][1] += Q::new(1.into(), 10.into());
        assert_refuses_under_poses(&[left.clone(), right.clone()]);
        assert!(matches!(
            certify_rounded_planar_section(&[left, right]),
            Err(RoundedPlanarSectionError::DisconnectedComponents { count: 2 })
        ));
    }

    #[test]
    fn a_side_with_three_incident_blocks_is_refused() {
        let blocks = [
            rectangle(0, 1, 0, 1, 1),
            rectangle(1, 2, 0, 1, 1),
            rectangle(1, 3, 0, 1, 1),
        ];
        assert_refuses_under_poses(&blocks);
        assert!(matches!(
            certify_rounded_planar_section(&blocks),
            Err(RoundedPlanarSectionError::SideUsedMoreThanTwice)
        ));
    }

    #[test]
    fn an_internal_void_touching_the_exterior_is_refused() {
        let blocks = grid(3, 3, &[(1, 1), (2, 2)]);
        assert_refuses_under_poses(&blocks);
        assert!(matches!(
            certify_rounded_planar_section(&blocks),
            Err(RoundedPlanarSectionError::NonManifoldBoundary)
                | Err(RoundedPlanarSectionError::BoundaryNotCertified(_))
        ));
    }

    fn assert_refuses_under_poses(blocks: &[RoundedPlanarBlock]) {
        for (turns, scale) in [
            (0, Q::from_integer(1.into())),
            (1, Q::new(3.into(), 2.into())),
            (2, Q::from_integer(7.into())),
            (3, Q::new(2.into(), 3.into())),
        ] {
            let mut placed = blocks.to_vec();
            transform(&mut placed, &scale, &[q(31), q(-23)], turns);
            assert!(
                certify_rounded_planar_section(&placed).is_err(),
                "refusal changed under turn {turns} and scale {scale}"
            );
        }
    }
}
