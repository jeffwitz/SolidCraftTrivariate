//! Optional tensor strips on the original direct construction. Whole stations
//! only. A partial join, degree transition or simplex ends the current run.
use super::{bernstein_to_power, bezier, direct::Plan, Cell, Kind, Point, Result, Q};
use crate::exact::{
    polynomial::power_to_bernstein,
    spline::{self, SplineError},
};
use num_traits::{One, Zero};
use std::collections::{hash_map::DefaultHasher, HashMap};
use std::hash::{Hash, Hasher};
use std::sync::Arc;

// Four transverse corners, height-major and depth-fastest, in the sweep frame.
type Section = [Q; 12];

#[derive(Debug, PartialEq, Eq)]
pub struct Strip {
    degree: usize,
    breaks: Vec<Q>,
    knots: Vec<Q>,
    controls: Vec<Section>,
    key: u64,
}

#[derive(Debug, PartialEq, Eq)]
pub struct Run {
    pub cells: Vec<usize>,
    pub spline: Arc<Strip>,
}

#[derive(Debug)]
pub struct LocalStrips {
    pub runs: Vec<Run>,
    /// Prisms and rational bands refer to original certified cells.
    pub retained: Vec<usize>,
    pub reused: usize,
}

impl Strip {
    pub fn degree(&self) -> usize {
        self.degree
    }
    pub fn knots(&self) -> &[Q] {
        &self.knots
    }
    /// One interval per original cell, even when its knot disappeared.
    pub fn breaks(&self) -> &[Q] {
        &self.breaks
    }
    pub fn controls(&self) -> &[[Q; 12]] {
        &self.controls
    }

    /// Restore each original cubic tensor in local coordinates by Boehm
    /// insertion followed by exact degree elevation.
    fn expand(&self) -> Result<Vec<Vec<Point>>> {
        let p = self.degree;
        let (mut knots, mut controls) = (self.knots.clone(), self.controls.clone());
        for u in &self.breaks[1..self.breaks.len() - 1] {
            for _ in knots.iter().filter(|v| *v == u).count()..p {
                (knots, controls) = spline::insert_once(p, &knots, &controls, u)
                    .map_err(|_| "mixed_strip_insertion")?;
            }
        }
        let mut out = Vec::new();
        for j in 0..self.breaks.len() - 1 {
            let rows = bezier::elevate(&controls[j * p..=j * p + p], 3)?;
            out.push(
                rows.iter()
                    .flat_map(|r| {
                        (0..4).map(move |k| std::array::from_fn(|i| r[k * 3 + i].clone()))
                    })
                    .collect(),
            );
        }
        Ok(out)
    }
}

/// Recover each component of the tensor in its minimum common sweep degree.
/// All transverse rows are certified affine by the direct constructor.
fn natural(cell: &Cell) -> Result<Option<Vec<Section>>> {
    if cell.weights.len() != cell.net.len() || cell.weights.iter().any(|w| w <= &Q::zero()) {
        return Err("mixed_strip_weight");
    }
    match (cell.kind, cell.net.len()) {
        (Kind::Prism { .. }, 20) | (Kind::Hex, 48) => return Ok(None),
        (Kind::Hex, 16) if cell.weights.iter().all(One::is_one) => {}
        _ => return Err("mixed_strip_lattice"),
    }
    let mut powers = Vec::new();
    for k in 0..12 {
        let line: [Q; 4] = std::array::from_fn(|i| cell.net[i * 4 + k / 3][k % 3].clone());
        powers.push(bernstein_to_power(&line));
    }
    let p = powers.iter().map(|a| a.len() - 1).max().unwrap_or(0);
    if p == 0 {
        return Err("mixed_strip_speed");
    }
    let rows = powers
        .iter()
        .map(|a| power_to_bernstein(a, p))
        .collect::<Result<Vec<_>>>()?;
    Ok(Some(
        (0..=p)
            .map(|i| std::array::from_fn(|k| rows[k][i].clone()))
            .collect(),
    ))
}

fn compress(rows: &[&[Section]], key: u64) -> Result<Strip> {
    let degree = rows[0].len() - 1;
    let mut width = Q::one();
    let mut breaks = vec![Q::zero()];
    let mut knots = vec![Q::zero(); degree + 1];
    let mut controls = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        if i > 0 {
            let left = rows[i - 1];
            if row[0] != left[degree] {
                return Err("mixed_strip_trace");
            }
            let speed = &left[degree][0] - &left[degree - 1][0];
            let next = &row[1][0] - &row[0][0];
            if speed <= Q::zero() || next <= Q::zero() {
                return Err("mixed_strip_speed");
            }
            width = width * next / speed;
        }
        let end = &breaks[i] + &width;
        knots.extend(vec![end.clone(); degree]);
        controls.extend_from_slice(&row[usize::from(i > 0)..]);
        breaks.push(end);
    }
    knots.push(breaks[rows.len()].clone());
    spline::validate_knots(degree, &knots, controls.len()).map_err(|_| "mixed_strip_knots")?;
    for u in &breaks[1..rows.len()] {
        for _ in 0..degree {
            match spline::remove_once(degree, &knots, &controls, u) {
                Ok(pair) => (knots, controls) = pair,
                Err(SplineError::KnotRemovalFailed) => break,
                Err(_) => return Err("mixed_strip_reduction"),
            }
        }
    }
    Ok(Strip {
        degree,
        breaks,
        knots,
        controls,
        key,
    })
}

fn chains(plan: &Plan, rows: &[Option<Vec<Section>>]) -> Result<Vec<Vec<usize>>> {
    let (mut next, mut prev) = (vec![None; rows.len()], vec![None; rows.len()]);
    for join in plan.joins.iter().filter(|j| j.axis == 0 && !j.partial) {
        let [a, b] = join.cells;
        if a >= b || b >= rows.len() {
            return Err("mixed_strip_station");
        }
        if let (Some(left), Some(right)) = (&rows[a], &rows[b]) {
            if left.len() == right.len()
                && (next[a].replace(b).is_some() || prev[b].replace(a).is_some())
            {
                return Err("mixed_strip_branch");
            }
        }
    }
    Ok((0..rows.len())
        .filter(|&i| rows[i].is_some() && prev[i].is_none())
        .map(|i| std::iter::successors(Some(i), |&j| next[j]).collect())
        .collect())
}

fn matches(plan: &Plan, ids: &[usize], spline: &Strip) -> Result<bool> {
    Ok(spline.breaks.len() == ids.len() + 1
        && spline
            .expand()?
            .iter()
            .zip(ids)
            .all(|(net, &id)| *net == plan.cells[id].net))
}

impl Plan {
    /// Build a derived view from a freshly certified direct plan. Reuse an
    /// old strip only after exact reconstruction in the current sweep frame.
    pub fn local_strips(
        &self,
        budget: usize,
        previous: Option<&LocalStrips>,
    ) -> Result<LocalStrips> {
        if self.cells.is_empty() || self.cells.len() > budget {
            return Err("mixed_strip_budget");
        }
        let mut view = LocalStrips {
            runs: vec![],
            retained: vec![],
            reused: 0,
        };
        let rows = self.cells.iter().map(natural).collect::<Result<Vec<_>>>()?;
        view.retained = rows
            .iter()
            .enumerate()
            .filter_map(|(i, r)| r.is_none().then_some(i))
            .collect();
        let cache: HashMap<_, _> = previous
            .into_iter()
            .flat_map(|v| v.runs.iter())
            .map(|r| (r.spline.key, &r.spline))
            .collect();
        for cells in chains(self, &rows)? {
            let input: Vec<_> = cells.iter().map(|&i| rows[i].as_deref().unwrap()).collect();
            let mut h = DefaultHasher::new();
            input.hash(&mut h);
            let key = h.finish();
            let old = cache.get(&key).copied();
            let spline = if let Some(s) = old.filter(|s| s.degree + 1 == input[0].len()) {
                if matches(self, &cells, s)? {
                    view.reused += 1;
                    Arc::clone(s)
                } else {
                    Arc::new(compress(&input, key)?)
                }
            } else {
                Arc::new(compress(&input, key)?)
            };
            if old.is_none_or(|s| !Arc::ptr_eq(s, &spline)) && !matches(self, &cells, &spline)? {
                return Err("mixed_strip_reconstruction");
            }
            view.runs.push(Run { cells, spline });
        }
        Ok(view)
    }
}

impl LocalStrips {
    /// Reassemble the local tensors in world coordinates, retaining the
    /// certified prism and rational charts without modifying the design.
    pub fn restore(&self, plan: &Plan) -> Result<Vec<Vec<Point>>> {
        let mut out = vec![None; plan.cells.len()];
        for &i in &self.retained {
            let c = plan.cells.get(i).ok_or("mixed_strip_index")?;
            if !matches!(
                (c.kind, c.net.len()),
                (Kind::Prism { .. }, 20) | (Kind::Hex, 48)
            ) || out[i].replace(plan.net(c)).is_some()
            {
                return Err("mixed_strip_retained");
            }
        }
        for r in &self.runs {
            let nets = r.spline.expand()?;
            if r.cells.len() != nets.len() {
                return Err("mixed_strip_count");
            }
            for (&i, net) in r.cells.iter().zip(nets) {
                let c = plan.cells.get(i).ok_or("mixed_strip_index")?;
                if net != c.net || out[i].is_some() || !c.weights.iter().all(One::is_one) {
                    return Err("mixed_strip_mismatch");
                }
                out[i] = Some(
                    net.iter()
                        .map(|v| super::world_point(plan.sweep_frame(), v))
                        .collect(),
                );
            }
        }
        out.into_iter()
            .collect::<Option<_>>()
            .ok_or("mixed_strip_missing")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn common_speed_after_unequal_intervals() {
        // x=2t, y=t² on t=[0,1] and [1,3]. In the second
        // parameter the speed is twice the first.
        let make = |x: i64, y: i64| {
            std::array::from_fn(|i| Q::from_integer((if i % 3 == 0 { x } else { y }).into()))
        };
        let left = [make(0, 0), make(1, 0), make(2, 1)];
        let right = [make(2, 1), make(4, 3), make(6, 9)];
        let s = compress(&[&left, &right], 0).unwrap();
        assert_eq!(s.controls.len(), 3);
        assert_eq!(s.breaks[2], Q::from_integer(3.into()));
        assert_eq!(s.expand().unwrap().len(), 2);
        let mut crease = right.clone();
        crease[1][1] += Q::one();
        let other = compress(&[&left, &crease], 0).unwrap();
        assert_eq!(other.controls.len(), 5);
    }
}
