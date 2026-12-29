//! Candidate geometry on the temporary hexahedral complex. An exact surface
//! and a positive local Jacobian are separate from global material coverage.
use super::*;
use crate::{
    constraint_system::Ratio,
    exact::{
        bezier::{self, Q},
        frame::{difference, Point3},
        vector::{cross3_q as cross, dot3_q as dot},
    },
    nurbs_body::{geometry, WideNurbsBody},
    nurbs_volume::rational,
};
use num_traits::{One, Signed, Zero};
use std::array::from_fn;
mod assemble;
mod inset;
mod profiles;
mod relax;
mod tensor;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Finish {
    Round,
    Bevel,
}

/// A checked analysis candidate. Parent and boundary indices are local to
/// this view. The caller must not install it as a new design solid.
#[derive(Debug)]
pub struct FittedView {
    pub body: WideNurbsBody,
    /// Corresponding original region and, on a contact strip, its crease.
    pub origins: Vec<(usize, Option<Edge>)>,
    pub layers: usize,
}

type H = [Q; 4];
fn fraction(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn add(a: &Point3, b: &Point3) -> Point3 {
    from_fn(|i| &a[i] + &b[i])
}
fn mul(p: &Point3, s: &Q) -> Point3 {
    from_fn(|i| &p[i] * s)
}
fn lift(p: &Point3) -> H {
    [p[0].clone(), p[1].clone(), p[2].clone(), Q::one()]
}

struct Stock {
    view: SharpView,
    normals: Map<Face, Point3>,
    topology: Complex,
}

fn normal(q: Face, pts: &[Point3]) -> Result<Point3> {
    let [a, b, c, d] = q.map(|v| &pts[v]);
    let n = cross(&difference(b, a), &difference(d, a));
    let len = crate::exact::polynomial::rational_sqrt(&dot(&n, &n))
        .filter(|s| !s.is_zero())
        .ok_or("non-rational or degenerate support normal")?;
    if !dot(&n, &difference(c, a)).is_zero() {
        return Err("nonplanar layer face");
    }
    Ok(mul(&n, &len.recip()))
}

impl Stock {
    fn new(view: SharpView) -> Result<Self> {
        let topology = Complex::build(&view.cells)?;
        let mut normals = Map::new();
        for &f in view.regions.keys() {
            normals.insert(f, normal(topology.cycle[&f], &view.points)?);
        }
        Ok(Self {
            view,
            topology,
            normals,
        })
    }
}

/// Fit one resolved set of straight sharp chains with one common measure.
/// Temporary parents use full-multiplicity contact knots. The original
/// body stays immutable even when a late orientation check refuses.
pub fn fit(
    source: &WideNurbsBody,
    edges: &[Edge],
    kind: Finish,
    size: Ratio,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    let r = rational(size);
    if !r.is_positive() {
        return Err("nonpositive edge measure".into());
    }
    let view = SharpView::from_body(source, budget)?;
    for p in &source.parents {
        if p.degrees != [1; 3] || p.controls.iter().any(|h| h[3] != p.controls[0][3]) {
            return Err("placement needs trilinear sharp spans".into());
        }
    }
    let mut stock = Stock::new(view)?;
    let mut ancestry: Map<_, _> = edges.iter().map(|&e| (key(e), key(e))).collect();
    if ancestry.len() != edges.len() {
        return Err("duplicate crease".into());
    }
    let mut layers = 0;
    loop {
        let plan = stock
            .view
            .plan(&ancestry.keys().copied().collect::<Vec<_>>())?;
        if plan.cells.len() > budget {
            return Err("inset cell budget exceeded".into());
        }
        if plan.sheet.is_empty() {
            let mut profiles = profiles::Profiles::new(&stock, &plan, &r, kind)?;
            let mut parents = tensor::parents(&stock, &profiles)?;
            if relax::improve(&stock, &plan, &mut profiles, &parents, &r)? {
                profiles.check(&stock)?;
                parents = tensor::parents(&stock, &profiles)?;
            }
            return assemble::finish(&stock, &profiles, source, parents, layers, &ancestry);
        }
        if layers >= edges.len() + 1 {
            return Err("unsettled sharp layer plan".into());
        }
        stock = inset::insert(stock, plan, &r, &mut ancestry)?;
        layers += 1;
    }
}
