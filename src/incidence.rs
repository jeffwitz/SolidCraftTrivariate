//! Exact whole-face incidence for linear through cubic integer Bézier nets.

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
        let mut collapsed_pairs = 0;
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
                collapsed_pairs += 1;
            }
        }
        let duplicate_pairs = (0..4)
            .flat_map(|a| (a + 1..4).map(move |b| (a, b)))
            .filter(|&(a, b)| corners[a] == corners[b])
            .count();
        if duplicate_pairs != collapsed_pairs {
            return Err("repeated face corners without a collapsed boundary side");
        }
        let mut unique = corners.to_vec();
        unique.sort();
        unique.dedup();
        // A single exactly collapsed side is a triangular (polar) face. More
        // degenerate corner patterns still have no supported face topology.
        if collapsed_pairs > 1 || unique.len() < 3 {
            return Err("collapsed face");
        }
        corners.sort();
        Ok(corners)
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

/// Reconstruct incidences within a whole-face template. Proving disjoint
/// interiors and ruling out partial contacts require a geometric family audit.
pub fn enumerate_faces(blocks: &[BracketBlock]) -> Result<Incidence, &'static str> {
    let mut ids = BTreeSet::new();
    let mut buckets = BTreeMap::<_, Vec<(BlockSide, Trace)>>::new();
    for block in blocks {
        if block.id.is_empty() || !ids.insert(&block.id) {
            return Err("invalid block identity");
        }
        if (block.degrees.iter().any(|d| !(1..=3).contains(d))
            && !matches!(block.degrees, [4 | 5 | 6, 1, 1]))
            || block.controls.len() != block.degrees.iter().map(|d| d + 1).product::<usize>()
            || block.controls.iter().any(|p| p[3] <= 0)
        {
            return Err("invalid block net");
        }
        for axis in 0..3 {
            for upper in [false, true] {
                let trace = extract(block, axis, upper);
                let key = trace.corner_key()?;
                let side = BlockSide {
                    block: block.id.clone(),
                    axis,
                    upper,
                };
                buckets.entry(key).or_default().push((side, trace));
            }
        }
    }
    let mut result = Incidence {
        interfaces: Vec::new(),
        exterior: Vec::new(),
    };
    for mut faces in buckets.into_values() {
        faces.sort_by(|a, b| a.0.cmp(&b.0));
        match faces.as_slice() {
            [(side, _)] => result.exterior.push(side.clone()),
            [(a, ta), (b, tb)] => {
                let target = *ta.degree.iter().chain(&tb.degree).max().unwrap();
                let first = ta.clone().elevated(target)?;
                let second = tb.clone().elevated(target)?;
                let mut matches = Vec::new();
                for swap in [false, true] {
                    for flip_first in [false, true] {
                        for flip_second in [false, true] {
                            let orientation = Orientation {
                                swap,
                                flip_first,
                                flip_second,
                            };
                            if first == second.oriented(orientation) {
                                matches.push(orientation);
                            }
                        }
                    }
                }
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
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::Trace;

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
}
