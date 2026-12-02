//! Coherent copies of a complete planar fan across existing axial interfaces.
//! This changes neither source layer endpoints nor the design-edge selection.

use super::{prism::*, *};
use crate::exact::{
    bezier::Q,
    frame::{difference, Point3},
    vector::{cross3_q, dot3_q},
};
use num_traits::Zero;
use std::collections::BTreeSet;

/// Source incidence distinguishes a genuine end cap from an unsupported
/// continuation. Cell owners remain source IDs after section preparation.
pub(crate) struct Columns {
    internal_caps: BTreeSet<(String, bool)>,
}

impl Columns {
    pub fn new(source: &NurbsBody) -> Self {
        Self {
            internal_caps: source
                .interfaces
                .iter()
                .flat_map(|i| [&i.first, &i.second])
                .filter(|r| r.axis == 2)
                .map(|r| (r.parent_id.clone(), r.upper))
                .collect(),
        }
    }

    /// The reference is first; following copies have an exact common planar
    /// translation, aligned corner order and their own unchanged axial span.
    pub fn copies(&self, cells: &[Cell], reference: &[Cell]) -> Result<Vec<Vec<Cell>>> {
        let mut result = vec![reference.to_vec()];
        let mut visited = reference
            .iter()
            .map(|c| c.id.clone())
            .collect::<BTreeSet<_>>();
        for upper in [false, true] {
            let mut current = reference.to_vec();
            while let Some(next) = self.adjacent(cells, &current, upper)? {
                if next.iter().any(|c| !visited.insert(c.id.clone())) {
                    return Err(PreparationError::UnsupportedPrism(
                        "axial preparation column revisits a source cell".into(),
                    ));
                }
                current = next.clone();
                result.push(next);
            }
        }
        Ok(result)
    }

    fn adjacent(&self, cells: &[Cell], fan: &[Cell], upper: bool) -> Result<Option<Vec<Cell>>> {
        let mut next = Vec::new();
        for cell in fan {
            let matches = cells
                .iter()
                .filter(|candidate| candidate.id != cell.id)
                .filter_map(|candidate| aligned_neighbor(cell, candidate, upper))
                .collect::<Vec<_>>();
            match matches.as_slice() {
                [] => {}
                [matched] => next.push(matched.clone()),
                _ => {
                    return Err(PreparationError::UnsupportedPrism(
                        "ambiguous whole-cap continuation of a preparation fan".into(),
                    ));
                }
            }
        }
        if next.is_empty() {
            let expected = fan.iter().any(|c| {
                c.owners
                    .iter()
                    .any(|id| self.internal_caps.contains(&(id.clone(), upper)))
            });
            return if expected {
                Err(PreparationError::UnsupportedPrism(
                    "source axial interface has no identical complete preparation fan".into(),
                ))
            } else {
                Ok(None)
            };
        }
        if next.len() != fan.len() {
            return Err(PreparationError::UnsupportedPrism(
                "only part of the preparation fan continues across an axial interface".into(),
            ));
        }
        let translation = difference(&next[0].quad[0], &fan[0].quad[0]);
        if next.iter().map(|c| &c.id).collect::<BTreeSet<_>>().len() != next.len()
            || fan.iter().zip(&next).any(|(a, b)| {
                b.delta != next[0].delta
                    || (0..4).any(|k| difference(&b.quad[k], &a.quad[k]) != translation)
            })
        {
            return Err(PreparationError::UnsupportedPrism(
                "axial preparation fan has incompatible layer intervals or section traces".into(),
            ));
        }
        Ok(Some(next))
    }
}

fn aligned_neighbor(current: &Cell, candidate: &Cell, upper: bool) -> Option<Cell> {
    if cross3_q(&current.delta, &candidate.delta)
        .iter()
        .any(|v| !v.is_zero())
        || dot3_q(&current.delta, &candidate.delta) <= Q::zero()
    {
        return None;
    }
    let cap = |cell: &Cell, upper| -> [Point3; 4] {
        cell.quad.each_ref().map(|p| {
            if upper {
                add(p, &cell.delta)
            } else {
                p.clone()
            }
        })
    };
    let from = cap(current, upper);
    let to = cap(candidate, !upper);
    (0..4)
        .find(|rotation| (0..4).all(|k| from[k] == to[(rotation + k) % 4]))
        .map(|rotation| candidate.rotate(rotation))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }
    fn cell(id: &str, x: i64, base: i64, height: i64, rotation: usize) -> Cell {
        Cell {
            id: id.into(),
            quad: [
                [x, 0, base],
                [x + 1, 0, base],
                [x + 1, 1, base],
                [x, 1, base],
            ]
            .map(|p| p.map(q)),
            delta: [q(0), q(0), q(height)],
            owners: BTreeSet::from([id.into()]),
            original: true,
        }
        .rotate(rotation)
    }

    #[test]
    fn axial_copies_keep_unequal_intervals_and_align_cyclic_parameters() {
        let lower = [cell("a", 0, 0, 3, 0), cell("b", 1, 0, 3, 0)];
        let upper = [cell("c", 0, 3, 2, 1), cell("d", 1, 3, 2, 3)];
        let cells = [lower.to_vec(), upper.to_vec()].concat();
        let columns = Columns {
            internal_caps: BTreeSet::new(),
        };
        let copies = columns.copies(&cells, &lower).unwrap();
        assert_eq!(copies.len(), 2);
        assert_eq!(copies[0][0].delta, [q(0), q(0), q(3)]);
        assert_eq!(copies[1][0].delta, [q(0), q(0), q(2)]);
        for (a, b) in copies[0].iter().zip(&copies[1]) {
            assert_eq!(a.quad.each_ref().map(|p| add(p, &a.delta)), b.quad);
        }
    }

    #[test]
    fn partial_fan_presence_refuses_without_mutating_sources() {
        let lower = [cell("a", 0, 0, 3, 0), cell("b", 1, 0, 3, 0)];
        let cells = [lower.to_vec(), vec![cell("c", 0, 3, 2, 0)]].concat();
        let before = format!("{cells:?}");
        let columns = Columns {
            internal_caps: BTreeSet::new(),
        };
        assert!(matches!(columns.copies(&cells, &lower),
            Err(PreparationError::UnsupportedPrism(reason)) if reason.contains("only part")));
        assert_eq!(format!("{cells:?}"), before);
    }

    #[test]
    fn changed_layer_intervals_and_unmatched_internal_caps_refuse() {
        let lower = [cell("a", 0, 0, 3, 0), cell("b", 1, 0, 3, 0)];
        let cells = [
            lower.to_vec(),
            vec![cell("c", 0, 3, 2, 0), cell("d", 1, 3, 4, 0)],
        ]
        .concat();
        let columns = Columns {
            internal_caps: BTreeSet::new(),
        };
        assert!(matches!(columns.copies(&cells, &lower),
            Err(PreparationError::UnsupportedPrism(reason)) if reason.contains("layer intervals")));
        let columns = Columns {
            internal_caps: BTreeSet::from([("a".into(), true)]),
        };
        assert!(matches!(columns.copies(&lower, &lower),
            Err(PreparationError::UnsupportedPrism(reason)) if reason.contains("no identical")));
    }
}
