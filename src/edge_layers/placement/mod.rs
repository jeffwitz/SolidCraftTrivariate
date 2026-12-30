//! Candidate geometry on the temporary hexahedral complex. An exact surface
//! and a positive local Jacobian are separate from global material coverage.
use super::*;
use crate::{
    constraint_system::Ratio,
    exact::{
        bezier::{self, Q},
        frame::{difference, Point3},
        vector::{
            add3_q as add, cross3_q as cross, dot3_q as dot, lift3_q as lift, scale3_q as mul,
        },
    },
    nurbs_body::{geometry, WideNurbsBody},
    nurbs_volume::rational,
};
use num_traits::{One, Signed, Zero};
use std::array::from_fn;
mod assemble;
mod cap;
mod generators;
mod inset;
pub(crate) mod margin;
mod metric;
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
        let first = match compact(source, stock.clone(), &specs, &r, budget, None, None) {
            Ok(v) => return Ok(v),
            Err(e) => e,
        };
        let mut reason = first.clone();
        let ordinary = specs.keys().all(|e| {
            stock.topology.boundary[e].iter().all(|f| {
                let n = &stock.normals[f];
                dot(n, n).is_one()
            })
        });
        if ordinary && sets.len() == 1 && stock.tubes.is_empty() {
            match stations::place(stock, source, &specs, &r, budget) {
                Ok(v) => return Ok(v),
                Err(why) => reason = format!("{first}, station closure: {why}"),
            }
        }
        // Avoid moving any station when the existing map is already valid.
        // On circular finishes retry the same plan with a common clock
        // and re-spaced straight rulings, retaining the original shell.
        if !stock.tubes.is_empty()
            && matches!(
                first.as_str(),
                "negative span Jacobian" | "unresolved or nonsimple span singularity"
            )
        {
            let mut other = stock.clone();
            let pinned = specs.keys().flatten().copied().collect();
            let clock = specs.values().map(|(size, _)| size).min().unwrap();
            if generators::distribute(&mut other, source, &pinned).is_ok() {
                match compact(source, other, &specs, &r, budget, None, Some(clock)) {
                    Ok(v) => return Ok(v),
                    Err(why) => reason.push_str(&format!(", generator spacing: {why}")),
                }
            }
        }
        if first == LANDING_CONFLICT {
            for sheet in landings(stock, specs.keys().copied(), budget)? {
                match compact(source, stock.clone(), &specs, &r, budget, Some(sheet), None) {
                    Ok(v) => return Ok(v),
                    Err(why) => reason.push_str(&format!(", support inset: {why}")),
                }
            }
        }
        Err(reason)
    }
}

/// A fan on each side of a crease can pin its old vertex to both
/// supports. Insert a single sheet first. Its side wall then carries
/// the entire opposite contact and detaches the old fan. Try the
/// smaller closed cover first, without changing an existing fit.
fn landings(
    stock: &Stock,
    edges: impl Iterator<Item = Edge>,
    budget: usize,
) -> Result<Vec<Map<Face, usize>>> {
    let m = &stock.topology;
    let turns = &stock.view.turns;
    let labels = m.supports(turns)?;
    let mut sides = None;
    for e in edges {
        let pair = key([0, 1].map(|i| labels[&m.boundary[&e][i]]));
        if turns[&e] != Turn::Convex || sides.replace(pair).is_some_and(|p| p != pair) {
            return Ok(vec![]);
        }
    }
    let mut choices = Vec::new();
    if let Some(pair) = sides {
        for f in pair {
            let sheet = cut::cover(m, turns, &labels, vec![f]);
            // Reentrant links can force both supports to move together.
            let both = pair.iter().all(|l| sheet.keys().any(|q| labels[q] == *l));
            if !both && stock.view.cells.len() + sheet.len() <= budget {
                choices.push(sheet);
            }
        }
    }
    choices.sort_by_key(Map::len);
    Ok(choices)
}

fn compact(
    source: &WideNurbsBody,
    mut stock: Stock,
    specs: &Map<Edge, (Q, Finish)>,
    r: &Q,
    budget: usize,
    pad: Option<Map<Face, usize>>,
    clock: Option<&Q>,
) -> std::result::Result<FittedView, String> {
    let mut ancestry: Map<_, _> = specs.keys().map(|&e| (e, e)).collect();
    let mut layers = 0;
    if let Some(sheet) = pad {
        let (cells, copies) = stock.topology.insert(&stock.view.cells, &sheet)?;
        let plan = Plan {
            cells,
            copies,
            sheet,
            sites: Map::new(),
            joints: Map::new(),
        };
        // Reserve twice the ordinary landing depth. A subsequent inset
        // clipped to 2/5 of this step still clears the contact measure.
        stock = inset::insert(stock, plan, &(r * fraction(3, 1)), &mut ancestry)?;
        layers += 1;
    }
    let limit = layers + specs.len() + 1;
    loop {
        let plan = stock
            .view
            .plan(&ancestry.keys().copied().collect::<Vec<_>>())?;
        if plan.cells.len() > budget {
            return Err("inset cell budget exceeded".into());
        }
        if plan.sheet.is_empty() {
            let mut profiles = profiles::Profiles::new(&stock, &plan, &ancestry, specs)?;
            if let Some(size) =
                clock.filter(|_| profiles.charts.is_empty() && !profiles.angular.is_empty())
            {
                runout::physical_clock(&stock, &mut profiles, size)?;
            } else {
                runout::align(&stock, &plan, &mut profiles, r)?;
            }
            let mut parents = match tensor::parents(&stock, &profiles) {
                Err(tensor::OVERFLOW) if profiles.charts.is_empty() => {
                    reencode(&stock, &plan, &mut profiles, r)?
                }
                result => result?,
            };
            if profiles.charts.is_empty() {
                if let Some(moved) = relax::improve(&stock, &plan, &mut profiles, &parents, r)? {
                    profiles.check(&stock)?;
                    match tensor::refresh(&stock, &profiles, &mut parents, &moved) {
                        Err(tensor::OVERFLOW) => {
                            parents = reencode(&stock, &plan, &mut profiles, r)?
                        }
                        result => result?,
                    }
                }
            }
            let allowed = runout::prepare(&stock, &plan, &profiles, &mut parents)?;
            let view = assemble::finish(&stock, &profiles, source, parents, layers, &ancestry)?;
            runout::check(allowed, &view)?;
            return Ok(view);
        }
        if layers >= limit {
            return Err("unsettled sharp layer plan".into());
        }
        stock = inset::insert(stock, plan, r, &mut ancestry)?;
        layers += 1;
    }
}

/// A projected relaxation can exceed storage even if the unrelaxed
/// control net fitted. Regenerate all stars after moving free vertices.
/// Contact curves and their prescribed endpoints remain fixed.
fn reencode(
    s: &Stock,
    plan: &Plan,
    profiles: &mut profiles::Profiles,
    r: &Q,
) -> Result<Vec<crate::nurbs_volume::WideNurbsVolume>> {
    relax::regrid(s, plan, profiles, r)?;
    profiles.rebalanced = true;
    tensor::parents(s, profiles)
}
