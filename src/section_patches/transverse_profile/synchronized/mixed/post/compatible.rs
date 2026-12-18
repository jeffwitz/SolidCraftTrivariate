//! Spline strings with compatible transverse stencils. The old extract()
//! remains the fixed-parameter, single-direction reference.
mod ends;
mod layout;
pub use layout::{GlobalNet, Layout};
mod fibres;
mod pace;

use super::extraction::{substitute, Joint};
use super::*;

impl super::super::direct::Plan {
    /// Recover a standalone cubic net on the same solid and incidence.
    /// The transverse parameters may change within each working element.
    /// Windows identify source regions, not affine point correspondences.
    /// Input must be an unmodified direct plan. No reference mapping is
    /// needed for the resulting spline.
    pub fn compatible(&self, budget: usize) -> Result<Spline> {
        let mut mesh = self.prepare(budget)?;
        // Validate the material incidences before any change of coordinates.
        let ids = mesh.glue()?;
        fibres::adapt(&mut mesh, 2, &self.frame.normal)?;
        fibres::adapt(&mut mesh, 1, &self.frame.y_axis)?;
        finish(mesh, &ids, Layout::Compatible, &[])
    }

    /// Select a global cubic layout. Counts use the weakest fragment
    /// of each original interface. The input is an unmodified direct plan.
    pub fn global(&self, budget: usize) -> Result<GlobalNet> {
        let mut mesh = self.prepare(budget)?;
        let ids = mesh.glue()?;
        fibres::adapt(&mut mesh, 2, &self.frame.normal)?;
        let mut base = mesh.clone();
        fibres::adapt(&mut base, 1, &self.frame.y_axis)?;
        let original = layout::Partition::original(&base);
        let reference = original.result(
            finish(base, &ids, Layout::Compatible, &[])?,
            Layout::Compatible,
        );
        let Some((mut pace, selected)) =
            pace::profile(&mesh, &self.frame.y_axis, &self.strips_by_cell)
        else {
            return Ok(reference);
        };
        let mut trial = mesh.clone();
        fibres::paced(&mut trial, 1, &self.frame.y_axis, Some(&pace))?;
        match pace::repair(&trial, &reference.spline, &self.strips_by_cell, &mut pace) {
            None => return Ok(reference),
            Some(true) => fibres::paced(&mut mesh, 1, &self.frame.y_axis, Some(&pace))?,
            Some(false) => mesh = trial,
        }
        if mesh.glue()? != ids {
            return Err("line_trace_changed");
        }

        let cost = selected.iter().filter(|v| **v).count();
        let limit = reference.spline.controls.len();
        let previous = reference.original_orders.clone();
        let mut best = reference;
        for layout in [Layout::Compact, Layout::Midpoint] {
            let mut work = mesh.clone();
            let mut parts = layout::Partition::original(&work);
            if layout == Layout::Midpoint {
                if cost > budget - work.elements.len() {
                    continue;
                }
                parts.bisect(&mut work, &selected)?;
            }
            let glued = work.glue()?;
            let candidate = parts.result(finish(work, &glued, layout, &previous)?, layout);
            if candidate.prefer(&best, limit) {
                best = candidate;
            }
        }
        Ok(best)
    }
}

fn finish(mesh: Mesh, ids: &[usize], layout: Layout, previous: &[usize]) -> Result<Spline> {
    if mesh.glue()? != ids {
        return Err("line_trace_changed");
    }
    let p = mesh.points.clone();
    let mut s = extraction::build(mesh, ids.to_vec())?;
    // First match the common rational cap gauge. Then join depth
    // strips, whose ramps have differing curvature at the cap.
    // Leave the nonuniform sketch events along the sweep until last.
    for axis in [1, 2, 0] {
        s.extend_lines(axis, &p, layout, previous, None)?;
    }
    Ok(s)
}

// One transverse extraction column (all 16 coefficients) on a given layer.
// Reuse a string only if the previous directions admit the same columns,
// including their weights, on all of its layers.
type Signature = Vec<(usize, Q)>;
type Layer = BTreeMap<Signature, usize>;
fn layer(s: &Spline, start: usize, d: usize) -> Option<Layer> {
    let mut columns = BTreeMap::<usize, Signature>::new();
    for i in (0..64).filter(|k| k / d % 4 == 0) {
        for (c, w) in &s.rows[start + i] {
            columns.entry(*c).or_default().push((i, w.clone()));
        }
    }
    if columns.len() != 16 {
        return None;
    }
    let ret: Layer = columns.into_iter().map(|(k, r)| (r, k)).collect();
    (ret.len() == 16).then_some(ret)
}

fn supports(s: &Spline) -> Vec<BTreeSet<usize>> {
    let mut support = vec![BTreeSet::new(); s.controls.len()];
    for (i, e) in s.elements.iter().enumerate() {
        for (k, _) in s.rows[e.first..e.first + e.len()].iter().flatten() {
            support[*k].insert(i);
        }
    }
    support
}

// After a substitution a cell must keep a full independent cubic basis.
// A normal endpoint must have exactly the two one-sided supports. In
// particular, an L-shaped cross-section cannot leak an extra active
// control into the third quadrant.
fn match_face(
    s: &Spline,
    support: &[BTreeSet<usize>],
    [l, r]: [usize; 2],
    d: usize,
) -> Option<Vec<(usize, [usize; 4])>> {
    let [a, b, c, e] = [l - 2 * d, l - d, r + d, r + 2 * d].map(|i| layer(s, i, d));
    let [a, b, c, e] = [a?, b?, c?, e?];
    let mut paths = Vec::new();
    for (row, f) in layer(s, l, d)? {
        let [a, b, c, e] = [*a.get(&row)?, *b.get(&row)?, *c.get(&row)?, *e.get(&row)?];
        if support[a] != support[b]
            || support[c] != support[e]
            || !support[b].is_disjoint(&support[c])
            || support[f].len() != support[b].len() + support[c].len()
            || !support[b].is_subset(&support[f])
            || !support[c].is_subset(&support[f])
        {
            return None;
        }
        paths.push((f, [a, b, c, e]));
    }
    Some(paths)
}

impl Spline {
    fn extend_lines(
        &mut self,
        axis: usize,
        points: &[H],
        layout: Layout,
        previous: &[usize],
        prescribed: Option<&[usize]>,
    ) -> Result<()> {
        let d = STRIDE[axis];
        let mut metric = Metric::new(self.elements.len());
        for f in self.faces.iter().filter(|f| f.axis != axis) {
            metric.link(f.pair, Q::one());
        }
        let mut js = BTreeMap::<usize, Joint>::new();
        let support = supports(self);
        for k in 0..self.faces.len() {
            let f = &self.faces[k];
            if f.axis != axis || prescribed.is_some_and(|orders| orders[k] == 0) {
                continue;
            }
            let [a, b] = f.pair.map(|i| &self.elements[i]);
            if a.kind != Kind::Hex || b.kind != Kind::Hex {
                continue;
            }
            let [l, r] = [a.first + 3 * d, b.first];
            let Some(t) = ratio(points, l, r, d) else {
                continue;
            };
            let (one, two) = smooth(points, l, r, &t, d);
            if !one {
                continue;
            }
            let Some(paths) = match_face(self, &support, [l, r], d) else {
                continue;
            };
            if paths
                .iter()
                .any(|(i, site)| js.get(i).is_some_and(|j| j.site != *site || j.t != t))
                || !metric.link(f.pair, &t / (Q::one() - &t))
            {
                continue;
            }
            let order = if two
                && !(axis == 1 && layout == Layout::Compact)
                && !prescribed.is_some_and(|orders| orders[k] == 1)
            {
                2
            } else {
                1
            };
            for (i, site) in paths {
                let j = js.entry(i).or_insert_with(|| Joint {
                    site,
                    order,
                    t: t.clone(),
                });
                j.order = j.order.max(order);
            }
            self.faces[k].left = t;
            self.faces[k].order = order;
        }
        if axis == 1 && layout != Layout::Compatible {
            ends::extend(self, previous, &mut js)?;
        }
        if !js.is_empty() {
            self.compose(js, points)?;
        }
        Ok(())
    }

    fn compose(&mut self, js: BTreeMap<usize, Joint>, p: &[H]) -> Result<()> {
        // Compose on the right so every previously established linear
        // identity on the Bernstein rows survives the next direction.
        let mut rows: Vec<_> = (0..self.controls.len())
            .map(|i| vec![(i, Q::one())])
            .collect();
        let n = self
            .rows
            .iter()
            .flatten()
            .map(|(i, _)| *i)
            .max()
            .ok_or("line_empty")?
            + 1;
        substitute(&mut self.controls, &mut rows, &js)?;
        if n < self.controls.len() {
            ends::adjacent(&mut self.controls, &mut rows, &js, n);
        }
        let mut index = vec![None; rows.len()];
        let mut controls = vec![];
        for (i, r) in self.rows.iter_mut().enumerate() {
            let mut out = BTreeMap::new();
            for (c, w) in r.iter() {
                for (j, a) in &rows[*c] {
                    let k = *index[*j].get_or_insert_with(|| {
                        controls.push(self.controls[*j].clone());
                        controls.len() - 1
                    });
                    *out.entry(k).or_insert_with(Q::zero) += a * w;
                }
            }
            *r = out.into_iter().collect();
            if r.iter()
                .any(|(j, w)| *w <= Q::zero() || controls[*j][3] <= Q::zero())
                || r.iter().map(|(_, w)| w).sum::<Q>() != Q::one()
                || apply(&controls, r) != p[i]
            {
                return Err("line_recovery");
            }
        }
        if controls.len() + js.values().map(|j| j.order).sum::<usize>() != self.controls.len() {
            return Err("line_dimension");
        }
        self.controls = controls;
        for e in &self.elements {
            let n = self.rows[e.first..e.first + e.len()]
                .iter()
                .flatten()
                .map(|(i, _)| i)
                .collect::<BTreeSet<_>>()
                .len();
            if n != e.len() {
                return Err("line_dependence");
            }
        }
        Ok(())
    }
}

/// Require the exact inherited orders plus simple inserted knots. Never
/// promote an old crease or silently accept a less regular replacement.
pub(super) fn prescribed(mesh: Mesh, orders: &[usize]) -> Result<Spline> {
    let ids = mesh.glue()?;
    let points = mesh.points.clone();
    let mut s = extraction::build(mesh, ids)?;
    for axis in 0..3 {
        s.extend_lines(axis, &points, Layout::Compatible, &[], Some(orders))?;
    }
    if !s.faces.iter().map(|f| f.order).eq(orders.iter().copied()) {
        return Err("rail_incompatible_extraction");
    }
    Ok(s)
}
