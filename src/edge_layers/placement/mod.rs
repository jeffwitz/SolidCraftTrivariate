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
mod cap;
mod inset;
mod prism;
mod profiles;
mod relax;
mod runout;
mod select;
mod support;
pub(crate) use select::{NamedSupport, Seed};
mod stations;
mod sweep;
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
    /// Boundary region index to the joint shared by three spherical tiles.
    pub corners: Map<usize, usize>,
    pub layers: usize,
    /// Only isolated first-order points at declared runout contacts.
    pub singular_vertices: Vec<crate::section_patches::SimpleVertex>,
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

pub(super) fn local_view<C: crate::exact::vector::Coefficient>(
    source: &crate::nurbs_body::TensorBody<C>,
    budget: usize,
    original: &str,
) -> std::result::Result<SharpView, String> {
    local_stock(source, budget, original).map(|s| s.view)
}

fn local_stock<C: crate::exact::vector::Coefficient>(
    source: &crate::nurbs_body::TensorBody<C>,
    budget: usize,
    original: &str,
) -> std::result::Result<Stock, String> {
    source.validate_structure()?;
    source.validate_interface_orientation()?;
    prism::stock(source, budget).map_err(|why| format!("{original}, local closure: {why}"))
}

#[derive(Clone)]
struct Stock {
    view: SharpView,
    normals: Map<Face, Point3>,
    topology: Complex,
    tubes: Map<usize, support::Tube>,
    bows: Map<Edge, support::Tube>,
}

/// Fit one resolved set of sharp chains with one common measure.
/// Temporary parents use full-multiplicity contact knots. The original
/// body stays immutable even when a late orientation check refuses.
pub fn fit(
    source: &WideNurbsBody,
    edges: &[Edge],
    kind: Finish,
    size: Ratio,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    fit_separated(source, &[FinishSet { edges, kind, size }], budget)
}

/// One operation resolved on the common sharp operand.
#[derive(Clone, Copy)]
pub struct FinishSet<'a> {
    pub edges: &'a [Edge],
    pub kind: Finish,
    pub size: Ratio,
}

/// Fit disjoint operations together only when their original edges
/// are explicitly supplied and their influence regions separate.
pub fn fit_separated(
    source: &WideNurbsBody,
    sets: &[FinishSet<'_>],
    budget: usize,
) -> std::result::Result<FittedView, String> {
    Prepared::new(source, budget)?.place(sets)
}

/// Keep resolution, fitting and any station fallback tied to the same
/// checked source and identical vertex IDs. A later edit to an already
/// fitted body gets a new preparation, never a cache keyed by a model ID.
pub(crate) struct Prepared<'a> {
    source: &'a WideNurbsBody,
    stock: Stock,
    budget: usize,
}

impl<'a> Prepared<'a> {
    pub(crate) fn new(
        source: &'a WideNurbsBody,
        budget: usize,
    ) -> std::result::Result<Self, String> {
        Ok(Self {
            source,
            stock: Stock::new(source, budget)?,
            budget,
        })
    }
    pub(crate) fn resolve(&self, seeds: &[Seed]) -> std::result::Result<Vec<Edge>, String> {
        select::resolve(self.source, &self.stock, seeds)
    }
    pub(crate) fn place(&self, sets: &[FinishSet<'_>]) -> std::result::Result<FittedView, String> {
        let stock = &self.stock;
        let source = self.source;
        let budget = self.budget;
        let mut specs = Map::new();
        for set in sets {
            let r = rational(set.size);
            if set.edges.is_empty() || !r.is_positive() {
                return Err("empty or nonpositive edge finish".into());
            }
            for &e in set.edges {
                if !stock.view.turns.contains_key(&key(e)) {
                    return Err("missing crease".into());
                }
                if specs.insert(key(e), (r.clone(), set.kind)).is_some() {
                    return Err("duplicate crease".into());
                }
            }
        }
        let r = specs
            .values()
            .map(|(r, _)| r)
            .max()
            .ok_or("empty selection")?
            .clone();
        if sets.len() > 1 {
            stock.separate(sets)?;
        }
        match compact(source, stock.clone(), &specs, &r, budget) {
            Ok(v) => Ok(v),
            Err(first) if sets.len() == 1 && stock.tubes.is_empty() => {
                stations::place(stock, source, &specs, &r, budget)
                    .map_err(|why| format!("{first}, station closure: {why}"))
            }
            Err(first) => Err(first),
        }
    }
}

fn compact(
    source: &WideNurbsBody,
    mut stock: Stock,
    specs: &Map<Edge, (Q, Finish)>,
    r: &Q,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    let mut ancestry: Map<_, _> = specs.keys().map(|&e| (e, e)).collect();
    let mut layers = 0;
    loop {
        let plan = stock
            .view
            .plan(&ancestry.keys().copied().collect::<Vec<_>>())?;
        if plan.cells.len() > budget {
            return Err("inset cell budget exceeded".into());
        }
        if plan.sheet.is_empty() {
            let mut profiles = profiles::Profiles::new(&stock, &plan, &ancestry, specs)?;
            runout::align(&stock, &plan, &mut profiles, r)?;
            let mut parents = match tensor::parents(&stock, &profiles) {
                Err(tensor::OVERFLOW) if profiles.charts.is_empty() => {
                    relax::regrid(&stock, &plan, &mut profiles, r)?;
                    profiles.rebalanced = true;
                    tensor::parents(&stock, &profiles)?
                }
                result => result?,
            };
            if profiles.charts.is_empty()
                && relax::improve(&stock, &plan, &mut profiles, &parents, r)?
            {
                profiles.check(&stock)?;
                parents = tensor::parents(&stock, &profiles)?;
            }
            let allowed = runout::prepare(&stock, &plan, &profiles, &mut parents)?;
            let view = assemble::finish(&stock, &profiles, source, parents, layers, &ancestry)?;
            runout::check(allowed, &view)?;
            return Ok(view);
        }
        if layers >= specs.len() + 1 {
            return Err("unsettled sharp layer plan".into());
        }
        stock = inset::insert(stock, plan, r, &mut ancestry)?;
        layers += 1;
    }
}
