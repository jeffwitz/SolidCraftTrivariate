//! Declare smooth approximation runs on projected sketch branches before
//! constructing any cut volumes. No deformed atlas or saved body is read.
pub use super::post::sector::{extrude_corner, extrude_corners, CornerFan, RimSource};
use super::*;

pub struct Plan {
    pub cells: Vec<Cell>,
    pub joins: Vec<Join>,
    pub volume: Q,
    pub volume_pi: Q,
    pub(super) frame: PocketFrame,
    pub(super) stations: Vec<Q>,
    pub(super) strips_by_cell: Vec<usize>,
}

impl Plan {
    /// Right-handed coordinates of the cut, used by derived integration views.
    pub fn sweep_frame(&self) -> &PocketFrame {
        &self.frame
    }

    pub fn net(&self, cell: &Cell) -> Vec<Point> {
        cell.net
            .iter()
            .map(|p| world_point(&self.frame, p))
            .collect()
    }
    pub fn prepare(&self, budget: usize) -> Result<post::Mesh> {
        post::from_cells(&self.cells, &self.joins, &self.frame, budget)
    }

    // Only the original constructor uses the physical displacement basis.
    pub(super) fn physical(self) -> Result<Atlas> {
        let Self {
            cells,
            joins,
            frame,
            volume,
            volume_pi,
            stations,
            strips_by_cell,
        } = self;
        let (basis, controls) = local::build(&cells, &joins, &stations, strips_by_cell, &frame)?;
        Ok(Atlas {
            frame,
            basis,
            controls,
            cells,
            joins,
            volume,
            volume_pi,
        })
    }
}

pub fn from_operations(input: &Json) -> Result<Plan> {
    operations(input, Fit::Direct)
}

pub fn plan(base: &Json, request: &TransverseProfileRequest, radius: Option<Q>) -> Result<Plan> {
    if radius.as_ref().is_some_and(|r| !r.is_positive()) {
        return Err("mixed_round_radius");
    }
    build(base, request, radius, Fit::Direct)
}

// Consecutive subarcs are exact subdivisions of a common strictly
// monotone cubic. The handle ratios recover their relative knot lengths.
// Do not interpolate across a sketch corner, turn or branch event.
pub(in super::super) fn interpolate(arcs: &[Vec<&Branch>; 2], r: &mut Strip) -> Result<()> {
    let n = (r.x.len() - 1) / 3;
    let mut h = vec![Q::one()];
    for j in 1..n {
        let i = 3 * j;
        let a = &r.x[i] - &r.x[i - 1];
        let b = &r.x[i + 1] - &r.x[i];
        if !a.is_positive() || !b.is_positive() {
            return Err("mixed_nonpositive_speed");
        }
        h.push(&h[j - 1] * b / a);
    }
    for (group, branches) in r.walls.iter_mut().zip(arcs) {
        for ((_, y), branch) in group.iter_mut().zip(branches) {
            if let Some(line) = branch.affine_ordinates(&r.x) {
                *y = line;
            } else {
                fit_run(branch, &r.x, y, &h)?;
            }
        }
    }
    Ok(())
}

// Preserve every knot value and both end handles. A failed enclosure
// breaks this smooth run, never the geometry certificate. A singleton
// already has the original whole-span proof from Branch::fit.
fn fit_run(branch: &Branch, x: &[Q], y: &mut [Q], h: &[Q]) -> Result<()> {
    if h.len() < 2 {
        return Ok(());
    }
    let candidate = clamped(y, h);
    for j in (0..x.len() - 1).step_by(3) {
        let coord = |p: &[Q]| std::array::from_fn(|k| p[j + k].clone());
        match branch.check(&coord(x), &coord(&candidate)) {
            Ok(()) => (),
            Err("crossing_refine") => {
                let m = h.len() / 2;
                fit_run(branch, &x[..=3 * m], &mut y[..=3 * m], &h[..m])?;
                return fit_run(branch, &x[3 * m..], &mut y[3 * m..], &h[m..]);
            }
            Err(e) => return Err(e),
        }
    }
    y.clone_from_slice(&candidate);
    Ok(())
}

// Tridiagonal system for one third of the first derivative at each
// knot. Strict diagonal dominance follows from positive knot intervals.
pub(super) fn clamped(y: &[Q], h: &[Q]) -> Vec<Q> {
    let n = h.len();
    let mut d = vec![Q::zero(); n + 1];
    let mut c = d.clone();
    d[0] = (&y[1] - &y[0]) / &h[0];
    d[n] = (&y[3 * n] - &y[3 * n - 1]) / &h[n - 1];
    for i in 1..n {
        let (a, b) = (&h[i - 1], &h[i]);
        let k = 3 * i;
        let rhs = b * (&y[k] - &y[k - 3]) / a + a * (&y[k + 3] - &y[k]) / b;
        let diag = a + b + a + b - b * &c[i - 1];
        d[i] = (rhs - b * &d[i - 1]) / &diag;
        c[i] = a / diag;
    }
    for i in (1..n).rev() {
        d[i] = &d[i] - &c[i] * &d[i + 1];
    }
    let mut out = y.to_vec();
    for i in 0..n {
        out[3 * i + 1] = &y[3 * i] + &h[i] * &d[i];
        out[3 * i + 2] = &y[3 * i + 3] - &h[i] * &d[i + 1];
    }
    out
}
