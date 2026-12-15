//! Tensor Q2 Lagrange coefficients per native knot span, linked exclusively by native incidence.
#[cfg(test)]
mod pocket_tests;
use super::super::{cross, dot};

use crate::{
    analysis_space::{face_axes, UnionFind},
    bezier::RationalBezierMap,
    constraint_system::Ratio,
    elasticity::Vector,
    extracted_space::{ElementBasisSample, ElementGeometrySample},
    incidence::Orientation,
    nurbs_body::NurbsBody,
    nurbs_interface::{normalized, reversed, source_tangent, BoundaryRegion, IDENTITY},
    nurbs_volume::rational as q,
};
use num_rational::BigRational as Q;
use std::collections::BTreeMap;

pub(super) type Result<T> = std::result::Result<T, &'static str>;
type Nodes = BTreeMap<[Q; 3], usize>;

pub(super) struct Cell {
    #[cfg(test)]
    pub network: Option<super::local_weight_probe::rail_network::Network>,
    #[cfg(test)]
    pub lifting: Option<super::local_weight_probe::Lifting>,
    #[cfg(test)]
    pub shaft_weights: Option<Box<[Ratio; 27]>>,
    pub patch: usize,
    pub domain: [[Ratio; 2]; 3],
    pub dofs: [usize; 27],
    pub rails: Vec<[(usize, bool); 2]>,
    geometry: RationalBezierMap,
    pub layers: Option<std::sync::Arc<[crate::volume_composition::Envelope]>>,
    pub sectors: Vec<crate::nurbs_body::map_class::SectorCorner>,
    pub vertex: Option<[bool; 3]>,
    pub(super) pole: Option<[usize; 3]>,
}

pub(super) fn index(n: usize) -> [usize; 3] {
    [n / 9, n / 3 % 3, n % 3]
}

impl Cell {
    pub fn sample(&self, uvw: Vector) -> Result<(ElementGeometrySample, ElementBasisSample)> {
        let map = crate::volume_composition::evaluate(
            &self.geometry,
            self.layers.as_deref().unwrap_or_default(),
            uvw,
        )?;
        let j = map.jacobian_columns;
        let cof = [cross(j[1], j[2]), cross(j[2], j[0]), cross(j[0], j[1])];
        let det = dot(j[0], cof[0]);
        if !det.is_finite() || det <= 0. {
            return Err("nonpositive native geometry Jacobian");
        }
        let b = uvw.map(|x| {
            [
                (1. - x) * (1. - 2. * x),
                4. * x * (1. - x),
                x * (2. * x - 1.),
            ]
        });
        let db = uvw.map(|x| [4. * x - 3., 4. - 8. * x, 4. * x - 1.]);
        let mut dofs = Vec::with_capacity(27);
        let mut values: Vec<f64> = Vec::with_capacity(27);
        let mut gradients: Vec<Vector> = Vec::with_capacity(27);
        for n in 0..27 {
            let at = index(n);
            let v = [0, 1, 2].map(|a| b[a][at[a]]);
            let d = [0, 1, 2].map(|a| db[a][at[a]] * v[(a + 1) % 3] * v[(a + 2) % 3]);
            // Reduce parametric derivatives before applying J^-T.
            // A constant trace kills the longitudinal derivative on the
            // pole. Other cofactors contain the vanishing pole tangent.
            // Thus the numerator is O(s+t) and the stiffness integrable.
            if let Some([i, _, _]) = self.pole.filter(|&[_, j, k]| n == j || n == k) {
                values[i] += v.iter().product::<f64>();
                for a in 0..3 {
                    gradients[i][a] += d[a];
                }
            } else {
                dofs.push(self.dofs[n]);
                values.push(v.iter().product());
                gradients.push(d);
            }
        }
        #[cfg(test)]
        if let Some(w) = &self.shaft_weights {
            super::shaft_weights::quotient(w, &mut values, &mut gradients)?;
            if let Some(net) = &self.network {
                net.apply(uvw, &mut values, &mut gradients);
            }
            if let Some(lift) = &self.lifting {
                lift.apply(uvw, &mut values, &mut gradients);
            }
        }
        for d in &mut gradients {
            *d = [0, 1, 2].map(|c| (0..3).map(|a| d[a] * cof[a][c]).sum::<f64>() / det);
        }
        Ok((
            ElementGeometrySample {
                position: map.position,
                jacobian_columns: j,
                determinant: det,
            },
            ElementBasisSample {
                dofs,
                values,
                physical_gradients: gradients,
            },
        ))
    }
}

pub(super) struct Space {
    pub cells: Vec<Cell>,
    pub ndof: usize,
    pub components: Vec<usize>,
    pub domains: Vec<[[Ratio; 2]; 3]>,
}

fn face_nodes(
    nodes: &Nodes,
    domain: [[Ratio; 2]; 3],
    side: &BoundaryRegion,
    o: Orientation,
    certified: bool,
) -> Result<BTreeMap<[Q; 2], usize>> {
    let axes = face_axes(side.axis);
    if !certified && axes.map(|a| domain[a]) != side.domain {
        return Err("polynomial C0 requires complete interface sides");
    }
    let end = q(domain[side.axis][usize::from(side.upper)]);
    Ok(nodes
        .iter()
        .filter(|(p, _)| {
            p[side.axis] == end
                && axes
                    .iter()
                    .enumerate()
                    .all(|(k, &a)| q(side.domain[k][0]) <= p[a] && p[a] <= q(side.domain[k][1]))
        })
        .map(|(p, id)| {
            let at = [0, 1].map(|a| {
                let src = source_tangent(o, a);
                normalized(&p[axes[src]], &side.domain[src], reversed(o, a))
            });
            (at, *id)
        })
        .collect())
}

pub(super) fn build(body: &NurbsBody) -> Result<Space> {
    build_space(body, None, 1)
}

pub(super) fn build_certified(body: &NurbsBody, max_cells: usize) -> Result<Space> {
    build_certified_at_level(body, max_cells, 0)
}
pub(super) fn build_certified_at_level(
    body: &NurbsBody,
    budget: usize,
    level: usize,
) -> Result<Space> {
    build_space(body, Some(budget), super::refinement::factor(level)?)
}

pub(super) fn build_space(body: &NurbsBody, budget: Option<usize>, steps: usize) -> Result<Space> {
    #[cfg(test)]
    let splits = super::local_weight_probe::split_plan()?;
    let certified = budget.is_some();
    let mut by_parent = BTreeMap::<String, Vec<_>>::new();
    if let Some(budget) = budget {
        let views = body.certified_spans(budget)?;
        super::refinement::check_budget(views.len(), steps, budget)?;
        for cell in views {
            by_parent
                .entry(cell.source.parent_id.clone())
                .or_default()
                .push((cell.source, cell.bounds, Some(cell.class)));
        }
    }
    let mut ties = Vec::new();
    let mut count = 0;
    let mut cells = Vec::new();
    let mut lattices = Vec::new();
    let mut domains = Vec::new();
    let mut ids = BTreeMap::new();
    for (patch, parent) in body.parents.iter().enumerate() {
        ids.insert(&parent.id, patch);
        domains.push(parent.domain().map_err(|_| "invalid native domain")?);
        let mut nodes = Nodes::new();
        let views = if certified {
            by_parent
                .remove(&parent.id)
                .ok_or("missing native analysis cells")?
        } else {
            parent
                .extract_bezier()
                .map_err(|_| "native span extraction failed")?
                .into_iter()
                .map(|v| {
                    let domain = v.domain;
                    (v, domain, None)
                })
                .collect()
        };
        for (source, bounds, class) in views {
            let (rails, vertex, collapsed) =
                class
                    .as_ref()
                    .map(|c| c.parts())
                    .unwrap_or((&[], None, None));
            #[cfg(test)]
            let restrictions = {
                let mut pieces = Vec::new();
                for child in
                    super::local_weight_probe::split_bounds(&splits, cells.len(), bounds, rails)?
                {
                    pieces.extend(super::refinement::subcells(&source, child, rails, steps)?);
                }
                pieces
            };
            #[cfg(not(test))]
            let restrictions = super::refinement::subcells(&source, bounds, rails, steps)?;
            for restricted in restrictions {
                let coords = restricted.domain.map(|[a, b]| {
                    let lo = q(a);
                    let hi = q(b);
                    let mid = (&lo + &hi) / num_bigint::BigInt::from(2);
                    [lo, mid, hi]
                });
                let dofs: [usize; 27] = std::array::from_fn(|n| {
                    let at = index(n);
                    let key = [0, 1, 2].map(|a| coords[a][at[a]].clone());
                    *nodes.entry(key).or_insert_with(|| {
                        count += 1;
                        count - 1
                    })
                });
                let pole = restricted
                    .rails
                    .iter()
                    .find(|r| Some(**r) == collapsed)
                    .map(|rail| {
                        let axis = 3 - rail[0].0 - rail[1].0;
                        let first = rail
                            .iter()
                            .map(|&(a, hi)| usize::from(hi) * 2 * [9, 3, 1][a])
                            .sum::<usize>();
                        [0, 1, 2].map(|i| first + i * [9, 3, 1][axis])
                    });
                if let Some([a, b, c]) = pole {
                    ties.extend([(dofs[a], dofs[b]), (dofs[a], dofs[c])]);
                }
                let mut sectors = vec![];
                if let Some(crate::nurbs_body::map_class::MapClass::Sectors { corners, .. }) =
                    &class
                {
                    for c in corners {
                        // A child corner may lie in the interior of a source
                        // edge. Its like-oriented source monomial remains a
                        // lower bound under a positive affine restriction.
                        let inherited = (0..3).all(|a| {
                            let end = usize::from(c.upper[a]);
                            source.domain[a][end] == restricted.domain[a][end]
                        });
                        if inherited
                            || restricted
                                .rails
                                .iter()
                                .any(|rail| rail.iter().all(|&(axis, end)| c.upper[axis] == end))
                        {
                            sectors.push(c.clone());
                        }
                    }
                }
                cells.push(Cell {
                    #[cfg(test)]
                    network: None,
                    #[cfg(test)]
                    lifting: None,
                    #[cfg(test)]
                    shaft_weights: None,
                    sectors,

                    vertex: vertex.filter(|v| {
                        (0..3).all(|a| {
                            let end = usize::from(v[a]);
                            source.domain[a][end] == restricted.domain[a][end]
                        })
                    }),
                    pole,
                    rails: restricted.rails,
                    patch,
                    domain: restricted.domain,
                    dofs,
                    geometry: restricted.geometry,
                    layers: None,
                });
            }
        }
        lattices.push(nodes);
    }
    let mut sets = UnionFind::new(count);
    for (a, b) in ties {
        sets.join(a, b);
    }
    let mut groups = UnionFind::new(lattices.len());
    for interface in &body.interfaces {
        let a = ids[&interface.first.parent_id];
        let b = ids[&interface.second.parent_id];
        let left = face_nodes(
            &lattices[a],
            domains[a],
            &interface.first,
            IDENTITY,
            certified,
        )?;
        let right = face_nodes(
            &lattices[b],
            domains[b],
            &interface.second,
            interface.orientation,
            certified,
        )?;
        if left.keys().ne(right.keys()) {
            return Err("incompatible oriented polynomial Q2 trace partition");
        }
        for (i, j) in left.values().zip(right.values()) {
            sets.join(*i, *j);
        }
        groups.join(a, b);
    }
    let components = (0..lattices.len()).map(|i| groups.find(i)).collect();
    let mut compact = BTreeMap::new();
    for cell in &mut cells {
        for i in &mut cell.dofs {
            let next = compact.len();
            *i = *compact.entry(sets.find(*i)).or_insert(next);
        }
    }
    Ok(Space {
        cells,
        ndof: compact.len(),
        domains,
        components,
    })
}

#[cfg(test)]
mod partial_tests;

impl Cell {
    /// Estimate endpoint layer width from the determinant along each
    /// midline. This only allocates quadrature, never certifies a map.
    pub(super) fn grading(&self) -> Result<Option<(usize, bool, usize)>> {
        if self.vertex.is_some() || !self.sectors.is_empty() || self.pole.is_some() {
            return Ok(None);
        }
        let det = |p| -> Result<f64> {
            let j = crate::volume_composition::evaluate(
                &self.geometry,
                self.layers.as_deref().unwrap_or_default(),
                p,
            )?
            .jacobian_columns;
            let d = dot(j[0], cross(j[1], j[2]));
            if d.is_finite() && d > 0. {
                Ok(d)
            } else {
                Err("invalid grading determinant")
            }
        };
        let middle = det([0.5; 3])?;
        let mut best = None;
        let mut ratio = 4_f64.powi(3);
        for axis in 0..3 {
            if self.rails.iter().flatten().any(|&(a, _)| a == axis) {
                continue;
            }
            for upper in [false, true] {
                let mut p = [0.5; 3];
                p[axis] = if upper { 1. } else { 0. };
                let r = middle / det(p)?;
                if r > ratio {
                    ratio = r;
                    let depth = (r.log(4.).ceil() as usize).min(12);
                    best = Some((axis, upper, depth));
                }
            }
        }
        Ok(best)
    }
}
