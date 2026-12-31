//! Offline parent-wise spline elasticity. Every knot and coefficient is private
//! to this analysis. No assumption on the extrusion axis or design history.
use super::{System, MAX_TRIPLETS};
use crate::{
    cubic,
    integration::Audit,
    mesh::{int, local, mix, q, real, stations, Interval},
    traces::Traces,
    Result,
};
use faer::sparse::Triplet;
use num_traits::{Signed, Zero};
use solidcraft_trivariate::{
    elasticity::{cross, dot, gauss, Vector},
    exact::{
        bezier::Q,
        spline,
        spline_tensor::{coordinates, index, map_axis},
    },
    nurbs_body::WideNurbsBody,
    nurbs_interface::{reversed, source_tangent, tangent_axes, BoundaryRegion, VolumeInterface},
    section_patches::{certify_contact_spans, ContactSpans, SimpleRail},
};
use std::collections::{BTreeMap, BTreeSet};
mod capacity;
mod components;
#[cfg(test)]
mod rail_tests;
mod singular;
pub use components::Prescription;
use components::{Map, Transform};
mod boundary;
pub use boundary::{BoundaryMap, FaceTrace};
mod extrema;
pub use extrema::BoundaryPeak;
mod geometry;
mod grid;
#[cfg(test)]
mod vertex_tests;
pub use geometry::{Face, Geometry};
mod integrate;
mod join;
mod loads;
pub use loads::{Load, Resultant, Study};

/// Select complete native boundary records, including partial parent sides.
pub struct Problem {
    pub fixed: BTreeSet<usize>,
    pub loaded: BTreeSet<usize>,
    pub pressure: f64,
    pub young: f64,
    pub poisson: f64,
    pub spacing: f64,
    /// Support grading depth. Zero disables extra grading.
    pub depth: usize,
    pub order: usize,
}

const MIN_DEGREE: usize = 3;
const MAX_DEGREE: usize = 8;

// A span touching a simple vertex or rail zero uses a transformed rule.
// Increase the order on its parent and on the immediate trace neighbours.
// The second ring retains the ordinary rule. This adds no field coefficients.
const CONTACT_ORDER: usize = 12;
// In a two-sector transverse map the weight removes a simple pole,
// leaving a finite angular factor that still depends on the geometry.
const RAIL_ORDER: usize = 16;
const NEIGHBOUR_ORDER: usize = 10;

/// Keep face verification, pressure transfer and stiffness on the same
/// parent-wise order. Degree plus one is a floor for rational integration.
fn integration_rules(body: &WideNurbsBody, requested: usize) -> Result<(Vec<usize>, ContactSpans)> {
    if requested == 0 {
        return Err("positive quadrature order required".into());
    }
    let mut orders = Vec::with_capacity(body.parents.len());
    for parent in &body.parents {
        let degree = parent.degrees.into_iter().max().unwrap().max(MIN_DEGREE);
        if degree > MAX_DEGREE {
            return Err(
                format!("native degree {degree} exceeds the analysis limit {MAX_DEGREE}").into(),
            );
        }
        orders.push(requested.max(degree + 1));
    }
    let contacts = certify_contact_spans(body)?;
    for line in &contacts.rails {
        singular::exterior(body, line)?;
    }
    if !contacts.vertices.is_empty() || !contacts.rails.is_empty() {
        let singular: BTreeSet<_> = contacts
            .vertices
            .iter()
            .map(|z| z.parent.as_str())
            .chain(contacts.rails.iter().map(|z| z.parent.as_str()))
            .collect();
        let mut neighbours = BTreeSet::new();
        for joint in &body.interfaces {
            for (here, there) in [(&joint.first, &joint.second), (&joint.second, &joint.first)] {
                if singular.contains(here.parent_id.as_str()) {
                    neighbours.insert(there.parent_id.as_str());
                }
            }
        }
        for (parent, order) in body.parents.iter().zip(&mut orders) {
            if contacts.rails.iter().any(|r| r.parent == parent.id) {
                *order = (*order).max(RAIL_ORDER.max(2 * requested.min(12)));
            } else if singular.contains(parent.id.as_str()) {
                *order = (*order).max(CONTACT_ORDER);
            } else if neighbours.contains(parent.id.as_str()) {
                *order = (*order).max(NEIGHBOUR_ORDER);
            }
        }
    }
    Ok((orders, contacts))
}

struct Patch {
    degrees: [usize; 3],
    offset: usize,
    knots: [Vec<Q>; 3],
    shape: [usize; 3],
    controls: Vec<[Q; 4]>,
}

pub struct Field {
    pub boundary: BoundaryMap,
    pub parents: usize,
    /// Isolated map zeros, indexed by parent and native parameters.
    pub singular_vertices: Vec<(usize, Vector)>,
    /// Segments in parent coordinates. Only the segment itself has no stress.
    pub singular_rails: Vec<(usize, [Vector; 2])>,
    pub spans: usize,
    pub free: usize,
    /// A requested edge pass produced precisely the support-only space.
    pub redundant_edges: bool,
    pub energy: f64,
    pub volume: f64,
    pub applied: Vector,
    pub reaction: Vector,
    /// Reactions in support order, with redundant constraints counted only once.
    pub reactions: Vec<Vector>,
    /// Integrated surface loads in input order, before adding body forces.
    pub resultants: Vec<Resultant>,
    pub residual: f64,
    degrees: Vec<[usize; 3]>,
    quadrature_orders: Vec<usize>,
    /// Spline displacement control vectors in parent and tensor order.
    coefficients: Vec<Vec<Vector>>,
    knots: Vec<[Vec<f64>; 3]>,
    geometry: Vec<Vec<[f64; 4]>>,
    skin: Vec<extrema::Window>,
    lame: [f64; 2],
}

struct Space {
    patches: Vec<Patch>,
    ids: BTreeMap<String, usize>,
    count: usize,
}

impl Space {
    fn patch(&self, r: &BoundaryRegion) -> &Patch {
        &self.patches[self.ids[&r.parent_id]]
    }
}

/// Single-pressure convenience entry point.
pub fn solve(body: &WideNurbsBody, p: &Problem) -> Result<Field> {
    solve_study(
        body,
        &Study {
            fixed: vec![p.fixed.clone()],
            loads: vec![(p.loaded.clone(), Load::Pressure(p.pressure))],
            body_force: [0.; 3],
            young: p.young,
            poisson: p.poisson,
            spacing: p.spacing,
            depth: p.depth,
            order: p.order,
        },
    )
}

pub fn solve_study(body: &WideNurbsBody, p: &Study) -> Result<Field> {
    solve_prescribed(body, p, &vec![[Some(0.); 3]; p.fixed.len()])
}

/// One Cartesian prescription per support in study order, in mm.
/// None leaves that component free. The same geometry serves every axis.
pub fn solve_prescribed(body: &WideNurbsBody, p: &Study, values: &[Prescription]) -> Result<Field> {
    solve_graded(body, p, values, false)
}

/// In addition to restraints, grade interior shoulders where a contact
/// ends inside a continuing face. No change to the input spline body.
pub fn solve_graded(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    shoulders: bool,
) -> Result<Field> {
    solve_targeted(body, p, values, Grading::Supports { shoulders })
}

/// Region groups are either supports with equal prescriptions or the
/// records of one surface load. Choosing a target changes the field
/// grid, never the load integral, the prescribed components or the CAD.
#[derive(Clone, Copy)]
pub enum Grading {
    /// Quarter the adjacent spans at support perimeters, optionally also
    /// at shoulders where a contact ends on a continuing wall.
    Supports { shoulders: bool },
    /// Bisect towards the edges of each surface load. Retain the
    /// mandatory breaks of the supports without extra support grading.
    SurfaceLoads,
}

pub fn solve_targeted(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    target: Grading,
) -> Result<Field> {
    solve_grid(body, p, values, target, false).map(|(field, _)| field)
}

/// Size a native study from an initial automatic spacing. If the
/// unconstrained grid estimate reaches the sparse block budget, double
/// that spacing and plan again. Return the actual spacing in mm. Never
/// use this entry point for a prescribed mesh size.
pub fn solve_automatic(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    target: Grading,
) -> Result<(Field, f64)> {
    solve_grid(body, p, values, target, true)
}

fn solve_grid(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    target: Grading,
    automatic: bool,
) -> Result<(Field, f64)> {
    if matches!(target, Grading::SurfaceLoads) && (p.loads.is_empty() || p.depth == 0) {
        return Err("load-edge refinement needs a surface load and positive depth".into());
    }
    if !(p.young.is_finite()
        && p.young > 0.
        && p.poisson > -1.
        && p.poisson < 0.5
        && p.spacing.is_finite()
        && p.spacing > 0.
        && p.depth <= 6
        && (4..=12).contains(&p.order))
    {
        return Err("invalid material, load or resolution".into());
    }
    p.check(body.boundary_regions.len(), values)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    if !body.embedded_edges.is_empty() {
        return Err("expected untrimmed parents without embedded edges".into());
    }
    let (orders, corners) = integration_rules(body, p.order)?;
    let (space, spacing, redundant_edges) = grid::build(body, p, values, target, automatic)?;
    let boundary = BoundaryMap::build(body, &space, p)?;
    components::check_rigid(body, &space, &boundary, p, values)?;
    let mut system = join::connect(body, &space, p, &boundary, values)?;
    capacity::check(&space, &system, MAX_TRIPLETS)?;
    let (mut field, surfaces) =
        integrate::run(body, p, &space, &system, &corners, boundary, orders)?;
    field.redundant_edges = redundant_edges;
    field.boundary.finish(&space, &mut system.rows, surfaces)?;
    Ok((field, spacing))
}

/// Physical sample from one parent, with stress in MPa.
pub struct Sample {
    pub position: Vector,
    pub displacement: Vector,
    pub stress: [Vector; 3],
}
impl Field {
    /// Degree used along each parent axis after exact elevation.
    pub fn degrees(&self) -> &[[usize; 3]] {
        &self.degrees
    }
    /// Gauss order on each parent, for bulk and face integration.
    pub fn quadrature_orders(&self) -> &[usize] {
        &self.quadrature_orders
    }
    /// Cartesian control coordinates in mm and their weight, last axis fastest.
    pub fn geometry(&self) -> &[Vec<[f64; 4]>] {
        &self.geometry
    }
    pub fn coefficients(&self) -> &[Vec<Vector>] {
        &self.coefficients
    }
    pub fn knots(&self) -> &[[Vec<f64>; 3]] {
        &self.knots
    }
    fn support(
        &self,
        parent: usize,
        uvw: Vector,
    ) -> Result<(integrate::Span, [integrate::Basis; 3])> {
        let k = self.knots.get(parent).ok_or("unknown parent")?;
        if uvw.iter().any(|u| !(0.0..=1.).contains(u)) {
            return Err("probe outside parent".into());
        }
        let d = self.degrees[parent];
        let shape = std::array::from_fn(|a| k[a].len() - d[a] - 1);
        let start = std::array::from_fn(|a| {
            k[a].partition_point(|x| *x <= uvw[a]).min(shape[a]) - d[a] - 1
        });
        let span = integrate::Span::new(shape, d, start, &self.geometry[parent]);
        let basis = std::array::from_fn(|a| integrate::basis(&k[a], d[a], start[a], uvw[a]));
        Ok((span, basis))
    }
    /// Undefined gradient on the proved zero set only.
    pub fn singular(&self, parent: usize, uvw: Vector) -> bool {
        self.singular_vertices.contains(&(parent, uvw))
            || self.singular_rails.iter().any(|&(id, [a, b])| {
                id == parent && (0..3).all(|k| a[k] <= uvw[k] && uvw[k] <= b[k])
            })
    }

    /// Knot values use the right limit except at the upper end.
    pub fn sample(&self, parent: usize, uvw: Vector) -> Result<Sample> {
        if self.singular(parent, uvw) {
            return Err("stress on a singular vertex or contact rail is undefined".into());
        }
        let (span, basis) = self.support(parent, uvw)?;
        let s = span.sample(basis)?;
        let mut displacement = [0.; 3];
        let mut grad = [[0.; 3]; 3];
        for (i, id) in span.ids.into_iter().enumerate() {
            let u = self.coefficients[parent][id];
            for j in 0..3 {
                displacement[j] += u[j] * s.values[i];
                for a in 0..3 {
                    grad[j][a] += u[j] * s.grad[i][a];
                }
            }
        }
        let [mu, lambda] = self.lame;
        let tr = grad[0][0] + grad[1][1] + grad[2][2];
        let stress = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                mu * (grad[i][j] + grad[j][i]) + if i == j { lambda * tr } else { 0. }
            })
        });
        Ok(Sample {
            position: s.x,
            displacement,
            stress,
        })
    }
}
