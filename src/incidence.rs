//! Exact whole-face incidence for bounded-degree integer Bézier nets.

use super::bracket::BracketBlock;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct BlockSide {
    pub block: String,
    pub axis: usize,
    pub upper: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Orientation {
    pub swap: bool,
    pub flip_first: bool,
    pub flip_second: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Interface {
    pub first: BlockSide,
    pub second: BlockSide,
    /// Transpose the second trace first, then reverse the requested output axes.
    pub orientation: Orientation,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Incidence {
    pub interfaces: Vec<Interface>,
    pub exterior: Vec<BlockSide>,
    /// Singular tensor sides that map to a positive-weight curve. These sides
    /// are neither interfaces nor members of the exterior face inventory.
    pub collapsed: Vec<CollapsedFace>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CollapsedFace {
    pub side: BlockSide,
    pub image: CollapsedFaceImage,
}

/// Exact image of a parameter face that is not a two-dimensional boundary
/// patch. CAD topology omits these parameter faces while retaining their
/// singular parameter sets for geometry and later analysis reporting.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CollapsedFaceImage {
    /// One tangent parameter collapses; the other traces this positive-weight
    /// homogeneous curve.
    Curve {
        direction: usize,
        controls: Vec<[i128; 4]>,
    },
    /// Both tangent parameters collapse to one projective point.
    Point { control: [i128; 4] },
}

#[derive(Clone, PartialEq, Eq)]
struct Trace {
    degree: [usize; 2],
    points: Vec<[i128; 4]>,
}

impl Trace {
    fn point(&self, i: usize, j: usize) -> [i128; 4] {
        self.points[i * (self.degree[1] + 1) + j]
    }

    fn corner_key(&self) -> Result<[[i128; 4]; 4], &'static str> {
        let [p, q] = self.degree;
        let mut corners = [
            self.point(0, 0),
            self.point(0, q),
            self.point(p, 0),
            self.point(p, q),
        ];
        corners = crate::exact::normalize_homogeneous_points(&corners)?
            .try_into()
            .map_err(|_| "invalid normalized face corners")?;
        let mut collapsed_edges = Vec::new();
        for (a, b, edge) in [
            (0, 2, 0), // v=0
            (1, 3, 1), // v=1
            (0, 1, 2), // u=0
            (2, 3, 3), // u=1
        ] {
            if corners[a] == corners[b] {
                if !self.boundary_is_point(edge)? {
                    return Err("closed face edge is not a point");
                }
                collapsed_edges.push(edge);
            }
        }
        let duplicate_pairs = (0..4)
            .flat_map(|a| (a + 1..4).map(move |b| (a, b)))
            .filter(|&(a, b)| corners[a] == corners[b])
            .count();
        if duplicate_pairs != collapsed_edges.len() {
            return Err("repeated face corners without a collapsed boundary side");
        }
        let mut unique = corners.to_vec();
        unique.sort();
        unique.dedup();
        // One collapsed side is triangular (polar). Two opposite point sides
        // form a valid bi-polar patch when the full trace is nondegenerate.
        // Adjacent point sides and point faces remain unsupported.
        let supported_polar = match collapsed_edges.as_slice() {
            [] => unique.len() == 4,
            [_] => unique.len() == 3,
            [0, 1] | [1, 0] | [2, 3] | [3, 2] => {
                unique.len() == 2 && crate::exact::homogeneous_controls_span_surface(&self.points)
            }
            _ => false,
        };
        if !supported_polar {
            return Err("collapsed face");
        }
        corners.sort();
        Ok(corners)
    }

    /// Return the collapsed tangential axis and its image curve controls.
    /// Projective equality is checked independently in each row using the
    /// shared exact homogeneous normalizer; no coordinate tolerance is used.
    fn collapsed_curve(
        &self,
        block_axis_for_tangent: [usize; 2],
    ) -> Result<Option<CollapsedFaceImage>, &'static str> {
        let normalized = crate::exact::normalize_homogeneous_points(&self.points)?;
        if normalized.windows(2).all(|pair| pair[0] == pair[1]) {
            return Ok(Some(CollapsedFaceImage::Point {
                control: normalized[0],
            }));
        }
        let mut candidates = Vec::new();
        for collapsed_axis in 0..2 {
            let other_axis = 1 - collapsed_axis;
            let row_count = self.degree[other_axis] + 1;
            let row_degree = self.degree[collapsed_axis];
            let mut curve = Vec::with_capacity(row_count);
            let mut scales = Vec::with_capacity(row_count * (row_degree + 1));
            let mut collapsed = true;
            for row in 0..row_count {
                let row_points: Vec<_> = (0..=row_degree)
                    .map(|i| {
                        if collapsed_axis == 0 {
                            self.point(i, row)
                        } else {
                            self.point(row, i)
                        }
                    })
                    .collect();
                let normalized = crate::exact::normalize_homogeneous_points(&row_points)?;
                if normalized.windows(2).any(|pair| pair[0] != pair[1]) {
                    collapsed = false;
                    break;
                }
                scales.extend(row_points.iter().map(homogeneous_scale));
                // Keep a single exact stored representative per row. The
                // positive weights were checked when the block was admitted.
                curve.push(row_points[0]);
            }
            if collapsed {
                if !rank_one_scales(&scales, row_count, row_degree + 1) {
                    // Row-wise projective equality alone can describe a
                    // regular surface with varying relative weights. Leave
                    // such a face to the ordinary polar-face classifier.
                    continue;
                }
                let normalized = crate::exact::normalize_homogeneous_points(&curve)?;
                if normalized.windows(2).all(|pair| pair[0] == pair[1]) {
                    return Ok(Some(CollapsedFaceImage::Point {
                        control: normalized[0],
                    }));
                }
                let curve = crate::exact::normalize_homogeneous(&curve)?;
                candidates.push(CollapsedFaceImage::Curve {
                    direction: block_axis_for_tangent[collapsed_axis],
                    controls: curve,
                });
            }
        }
        match candidates.as_slice() {
            [] => Ok(None),
            [candidate] => Ok(Some(candidate.clone())),
            _ => Err("collapsed face has multiple singular directions"),
        }
    }

    fn boundary_is_point(&self, edge: usize) -> Result<bool, &'static str> {
        let [p, q] = self.degree;
        let points: Vec<_> = match edge {
            0 => (0..=p).map(|i| self.point(i, 0)).collect(),
            1 => (0..=p).map(|i| self.point(i, q)).collect(),
            2 => (0..=q).map(|j| self.point(0, j)).collect(),
            _ => (0..=q).map(|j| self.point(p, j)).collect(),
        };
        let normalized = crate::exact::normalize_homogeneous_points(&points)?;
        Ok(normalized.windows(2).all(|pair| pair[0] == pair[1]))
    }

    fn oriented(&self, o: Orientation) -> Self {
        let [p, q] = self.degree;
        let degree = if o.swap { [q, p] } else { [p, q] };
        let mut points = Vec::new();
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                let a = if o.flip_first { degree[0] - i } else { i };
                let b = if o.flip_second { degree[1] - j } else { j };
                points.push(if o.swap {
                    self.point(b, a)
                } else {
                    self.point(a, b)
                });
            }
        }
        Self { degree, points }
    }

    fn elevated(self, target: usize) -> Result<Self, &'static str> {
        let (degree, points) = crate::exact::elevate_tensor_face(self.degree, self.points, target)?;
        Ok(Self { degree, points })
    }

    fn primitive_elevated(&self, target: usize) -> Result<Self, &'static str> {
        Ok(Self {
            degree: [target; 2],
            points: crate::exact::projective::canonical_face(self.degree, &self.points, target)?,
        })
    }
}

fn matching_orientations(first: &Trace, second: &Trace) -> Vec<Orientation> {
    let mut matches = Vec::new();
    for swap in [false, true] {
        for flip_first in [false, true] {
            for flip_second in [false, true] {
                let orientation = Orientation {
                    swap,
                    flip_first,
                    flip_second,
                };
                if *first == second.oriented(orientation) {
                    matches.push(orientation);
                }
            }
        }
    }
    matches
}

/// A bounded longitudinal spline degree and low transverse degrees cover the
/// exact products needed by rational offset bands. This is a structural budget,
/// not a geometric or analysis certificate.
fn admitted_degrees(degrees: [usize; 3]) -> bool {
    degrees.iter().all(|d| (1..=3).contains(d))
        || (degrees.iter().all(|d| (1..=12).contains(d))
            && degrees.iter().filter(|d| **d > 3).count() <= 1
            && degrees.contains(&1))
}

fn homogeneous_scale(point: &[i128; 4]) -> u128 {
    point.iter().fold(0, |gcd, coordinate| {
        crate::exact::gcd_i128(gcd as i128, *coordinate)
    })
}

fn rank_one_scales(scales: &[u128], rows: usize, columns: usize) -> bool {
    if scales.len() != rows * columns || rows == 0 || columns == 0 {
        return false;
    }
    let pivot = scales[0];
    scales.iter().enumerate().all(|(index, &scale)| {
        let row = index / columns;
        let column = index % columns;
        scale.checked_mul(pivot) == scales[row * columns].checked_mul(scales[column])
    })
}

fn extract(block: &BracketBlock, axis: usize, upper: bool) -> Trace {
    let [p, q, r] = block.degrees;
    let mut points = Vec::new();
    let fixed = if upper { block.degrees[axis] } else { 0 };
    for i in 0..=p {
        for j in 0..=q {
            for k in 0..=r {
                if [i, j, k][axis] == fixed {
                    points.push(block.controls[(i * (q + 1) + j) * (r + 1) + k].map(i128::from));
                }
            }
        }
    }
    let degree = match axis {
        0 => [q, r],
        1 => [p, r],
        _ => [p, q],
    };
    Trace { degree, points }
}

/// Classify a complete clamped parent side from its control lattice. The
/// rank-one weight check is independent of the tangential spline bases.
pub(crate) fn collapsed_parent_side(
    parent: &crate::nurbs_volume::NurbsVolume,
    axis: usize,
    upper: bool,
) -> Result<Option<CollapsedFaceImage>, &'static str> {
    let tangents = match axis {
        0 => [1, 2],
        1 => [0, 2],
        2 => [0, 1],
        _ => return Err("invalid parent side axis"),
    };
    let degree = tangents.map(|a| parent.shape[a] - 1);
    let mut at = [0; 3];
    at[axis] = if upper { parent.shape[axis] - 1 } else { 0 };
    let mut points = Vec::new();
    for i in 0..=degree[0] {
        at[tangents[0]] = i;
        for j in 0..=degree[1] {
            at[tangents[1]] = j;
            points.push(
                parent.controls[crate::exact::spline_tensor::index(parent.shape, at)]
                    .map(i128::from),
            );
        }
    }
    Trace { degree, points }.collapsed_curve(tangents)
}

/// Reconstruct incidences within a whole-face template. Proving disjoint
/// interiors and ruling out partial contacts require a geometric family audit.
pub fn enumerate_faces(blocks: &[BracketBlock]) -> Result<Incidence, &'static str> {
    let mut ids = BTreeSet::new();
    let mut buckets = BTreeMap::<_, Vec<(BlockSide, Trace)>>::new();
    let mut collapsed = Vec::new();
    for block in blocks {
        if block.id.is_empty() || !ids.insert(&block.id) {
            return Err("invalid block identity");
        }
        if !admitted_degrees(block.degrees)
            || block.controls.len() != block.degrees.iter().map(|d| d + 1).product::<usize>()
            || block.controls.iter().any(|p| p[3] <= 0)
        {
            return Err("invalid block net");
        }
        for axis in 0..3 {
            for upper in [false, true] {
                let trace = extract(block, axis, upper);
                let tangent_axes = match axis {
                    0 => [1, 2],
                    1 => [0, 2],
                    _ => [0, 1],
                };
                let side = BlockSide {
                    block: block.id.clone(),
                    axis,
                    upper,
                };
                if let Some(image) = trace.collapsed_curve(tangent_axes)? {
                    collapsed.push(CollapsedFace { side, image });
                    continue;
                }
                let key = trace.corner_key()?;
                buckets.entry(key).or_default().push((side, trace));
            }
        }
    }
    let mut result = Incidence {
        interfaces: Vec::new(),
        exterior: Vec::new(),
        collapsed,
    };
    for mut faces in buckets.into_values() {
        faces.sort_by(|a, b| a.0.cmp(&b.0));
        match faces.as_slice() {
            [(side, _)] => result.exterior.push(side.clone()),
            [(a, ta), (b, tb)] => {
                let target = *ta.degree.iter().chain(&tb.degree).max().unwrap();
                let fast = ta.clone().elevated(target).and_then(|first| {
                    tb.clone()
                        .elevated(target)
                        .map(|second| matching_orientations(&first, &second))
                });
                let matches = match fast {
                    Ok(matches) if !matches.is_empty() => matches,
                    _ => matching_orientations(
                        &ta.primitive_elevated(target)?,
                        &tb.primitive_elevated(target)?,
                    ),
                };
                if matches.len() != 1 {
                    return Err("nonunique or incompatible trace");
                }
                result.interfaces.push(Interface {
                    first: a.clone(),
                    second: b.clone(),
                    orientation: matches[0],
                });
            }
            _ => return Err("nonmanifold face"),
        }
    }
    result.interfaces.sort_by(|a, b| a.first.cmp(&b.first));
    result.exterior.sort();
    result.collapsed.sort_by(|a, b| a.side.cmp(&b.side));
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::{enumerate_faces, extract, BracketBlock, CollapsedFaceImage, Trace};

    fn prism_with_collapsed_bottom() -> BracketBlock {
        let controls = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| {
                    (0_i64..=1).map(move |k| if k == 0 { [i, 0, 0, 1] } else { [i, j, 1, 1] })
                })
            })
            .collect();
        BracketBlock {
            id: "collapsed".into(),
            degrees: [1, 1, 1],
            controls,
        }
    }

    fn point_face() -> BracketBlock {
        let controls = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| {
                    (0_i64..=1).map(move |k| if k == 0 { [0, 0, 0, 1] } else { [i, j, 1, 1] })
                })
            })
            .collect();
        BracketBlock {
            id: "point-face".into(),
            degrees: [1, 1, 1],
            controls,
        }
    }

    fn near_collapsed_bottom() -> BracketBlock {
        let controls = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=2).flat_map(move |j| {
                    (0_i64..=1).map(move |k| {
                        if k == 0 {
                            [i, if i == 1 && j == 1 { 1 } else { 0 }, 0, 1]
                        } else {
                            [i, j, 1, 1]
                        }
                    })
                })
            })
            .collect();
        BracketBlock {
            id: "near-collapsed".into(),
            degrees: [1, 2, 1],
            controls,
        }
    }

    fn polar_face_neighbors() -> Vec<BracketBlock> {
        let left = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| {
                    (0_i64..=1).map(move |k| {
                        if i == 0 {
                            [0, j, k, 1]
                        } else {
                            [1, j, if j == 0 { 0 } else { k }, 1]
                        }
                    })
                })
            })
            .collect();
        let right = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| {
                    (0_i64..=1).map(move |k| {
                        if i == 0 {
                            [1, j, if j == 0 { 0 } else { k }, 1]
                        } else {
                            [2, j, k, 1]
                        }
                    })
                })
            })
            .collect();
        vec![
            BracketBlock {
                id: "polar-left".into(),
                degrees: [1, 1, 1],
                controls: left,
            },
            BracketBlock {
                id: "polar-right".into(),
                degrees: [1, 1, 1],
                controls: right,
            },
        ]
    }

    fn nonseparable_bipolar_face_block() -> BracketBlock {
        let mut controls = Vec::new();
        for i in 0_i64..=1 {
            for j in 0_i64..=2 {
                for k in 0_i64..=1 {
                    if i == 0 {
                        controls.push([0, j, k, 1]);
                    } else {
                        let weight = if j == 1 && k == 1 { 2 } else { 1 };
                        let z = if j == 1 { 1 } else { 0 };
                        controls.push([weight, j * weight, z * weight, weight]);
                    }
                }
            }
        }
        BracketBlock {
            id: "nonseparable-bipolar-face".into(),
            degrees: [1, 2, 1],
            controls,
        }
    }

    #[test]
    fn corner_key_normalizes_each_projective_point_independently() {
        let unit_scale = Trace {
            degree: [1, 1],
            points: vec![[0, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1], [1, 1, 0, 1]],
        };
        let independent_scales = Trace {
            degree: [1, 1],
            points: vec![[0, 0, 0, 5], [0, 7, 0, 7], [11, 0, 0, 11], [13, 13, 0, 13]],
        };
        assert_eq!(
            unit_scale.corner_key().unwrap(),
            independent_scales.corner_key().unwrap()
        );
    }

    #[test]
    fn one_exactly_collapsed_boundary_is_a_valid_polar_face() {
        let polar = Trace {
            degree: [1, 1],
            points: vec![[0, 0, 0, 1], [0, 1, 0, 1], [0, 0, 0, 1], [1, 0, 0, 1]],
        };
        assert!(polar.corner_key().is_ok());
    }

    #[test]
    fn closed_nonconstant_boundary_is_still_rejected() {
        let closed_curve = Trace {
            degree: [2, 1],
            points: vec![
                [0, 0, 0, 1],
                [0, 1, 0, 1],
                [1, 0, 0, 1],
                [1, 1, 0, 1],
                [0, 0, 0, 1],
                [2, 0, 0, 1],
            ],
        };
        assert_eq!(
            closed_curve.corner_key(),
            Err("closed face edge is not a point")
        );
    }

    #[test]
    fn detects_exact_face_collapsed_to_positive_weight_curve() {
        let incidence = enumerate_faces(&[prism_with_collapsed_bottom()]).unwrap();
        assert_eq!(incidence.collapsed.len(), 1);
        assert_eq!(incidence.collapsed[0].side.axis, 2);
        assert!(!incidence.collapsed[0].side.upper);
        assert!(matches!(
            &incidence.collapsed[0].image,
            CollapsedFaceImage::Curve { direction: 1, controls } if controls.len() == 2
        ));
        assert!(incidence
            .exterior
            .iter()
            .all(|side| side.axis != 2 || side.upper));
    }

    #[test]
    fn collapsed_topology_is_serialized_only_when_present() {
        let empty = crate::bracket_json::topology(&super::Incidence {
            interfaces: Vec::new(),
            exterior: Vec::new(),
            collapsed: Vec::new(),
        });
        assert!(empty.field("collapsed_faces").is_err());

        let incidence = enumerate_faces(&[prism_with_collapsed_bottom()]).unwrap();
        let topology = crate::bracket_json::topology(&incidence);
        let collapsed = topology.field("collapsed_faces").unwrap().items().unwrap();
        assert_eq!(collapsed.len(), 1);
        assert_eq!(
            collapsed[0].field("block").unwrap().text().unwrap(),
            "collapsed"
        );
        assert_eq!(collapsed[0].field("side").unwrap().text().unwrap(), "w0");
        assert_eq!(
            collapsed[0]
                .field("direction")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            1
        );
    }

    #[test]
    fn point_faces_are_recorded_and_one_quantum_near_collapses_are_refused() {
        let incidence = enumerate_faces(&[point_face()]).unwrap();
        assert_eq!(incidence.collapsed.len(), 1);
        assert!(matches!(
            &incidence.collapsed[0].image,
            CollapsedFaceImage::Point { .. }
        ));
        assert_eq!(
            enumerate_faces(&[near_collapsed_bottom()]).unwrap_err(),
            "closed face edge is not a point"
        );
    }

    #[test]
    fn rowwise_projective_collapse_requires_a_common_factor() {
        let controls = (0_i64..=1)
            .flat_map(|i| {
                (0_i64..=1).flat_map(move |j| {
                    (0_i64..=1).map(move |k| {
                        if k == 0 {
                            let scale = match (i, j) {
                                (0, 0) | (1, 0) | (1, 1) => 1,
                                _ => 2,
                            };
                            [i * scale, 0, 0, scale]
                        } else {
                            [i, j, 1, 1]
                        }
                    })
                })
            })
            .collect();
        let block = BracketBlock {
            id: "nonseparable-row-scales".into(),
            degrees: [1, 1, 1],
            controls,
        };
        let face = extract(&block, 2, false);
        assert_eq!(face.collapsed_curve([0, 1]).unwrap(), None);
        assert!(face.corner_key().is_err());
    }

    #[test]
    fn nonseparable_weights_fall_back_to_valid_bipolar_surface_incidence() {
        let block = nonseparable_bipolar_face_block();
        let face = extract(&block, 0, true);
        assert_eq!(face.collapsed_curve([1, 2]).unwrap(), None);
        let projective_rows = [face.point(0, 0), face.point(1, 0), face.point(2, 0)];
        assert!(crate::exact::homogeneous_controls_span_surface(
            &projective_rows
        ));
        assert!(face.corner_key().is_ok());
        let incidence = enumerate_faces(&[block]).unwrap();
        assert!(incidence.collapsed.is_empty());
        assert_eq!(incidence.exterior.len(), 6);
    }

    #[test]
    fn two_polar_faces_have_one_exact_interface_orientation() {
        let incidence = enumerate_faces(&polar_face_neighbors()).unwrap();
        assert_eq!(incidence.interfaces.len(), 1);
        assert_eq!(incidence.interfaces[0].first.axis, 0);
        assert_eq!(incidence.interfaces[0].second.axis, 0);
        assert!(incidence.collapsed.is_empty());
    }
}
