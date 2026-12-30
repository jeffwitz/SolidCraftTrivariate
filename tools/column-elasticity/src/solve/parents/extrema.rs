//! Numerical search on the displacement spline restricted to the exterior.
//! The field is continuous on the closed side even at a vertex at which
//! stress is undefined. No inverse Jacobian or display triangle is used.
use super::*;
use solidcraft_trivariate::exact::bezier::bisect_tensor_f64;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

type Range = [f64; 2];
type Control = [f64; 4];

// A queue limit cannot silently turn a sample into a converged peak. Keep
// the upper estimates of every panel not examined further.
const MAX_PENDING: usize = 1 << 14;
const MAX_SPLITS: usize = 1 << 16;

/// Maximum travel over native exterior regions, in millimetres. This is
/// a numerical enclosure for the discrete field, not a discretization
/// error estimate or a directed-rounding certificate.
#[derive(Clone, Copy, Debug)]
pub struct BoundaryPeak {
    pub value: f64,
    pub position: Vector,
    pub displacement: Vector,
    pub parent: usize,
    pub region: usize,
    pub uvw: Vector,
    pub upper_estimate: f64,
    pub subdivisions: usize,
}

impl BoundaryPeak {
    pub fn relative_gap(&self) -> f64 {
        if self.upper_estimate == 0. {
            0.
        } else {
            (self.upper_estimate - self.value) / self.upper_estimate
        }
    }

    /// The search target scales with the field, not the size of the CAD model.
    pub fn complete(&self) -> bool {
        self.relative_gap() <= f64::EPSILON.sqrt()
    }
}

#[derive(Clone, Copy)]
pub(super) struct Window {
    parent: usize,
    region: usize,
    axis: usize,
    upper: bool,
    bounds: [Range; 2],
}

pub(super) fn windows(body: &WideNurbsBody, s: &Space) -> Vec<Window> {
    body.boundary_regions
        .iter()
        .enumerate()
        .map(|(region, w)| {
            let r = &w.region;
            Window {
                parent: s.ids[&r.parent_id],
                region,
                axis: r.axis,
                upper: r.upper,
                bounds: r.domain.map(|range| range.map(|t| real(&q(t)))),
            }
        })
        .collect()
}

fn norm(a: Vector) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}

fn project([a, b, c, w]: Control) -> Vector {
    [a / w, b / w, c / w]
}

fn portions(k: &[f64], p: usize, [lo, hi]: Range) -> Result<Vec<(usize, Range)>> {
    if !(0. <= lo && lo < hi && hi <= 1.) {
        return Err("unresolved exterior window in field coordinates".into());
    }
    let starts = k.len().checked_sub(2 * p + 1).ok_or("short knot vector")?;
    let out = (0..starts)
        .filter_map(|i| {
            let a = k[i + p].max(lo);
            let b = k[i + p + 1].min(hi);
            (a < b).then_some((i, [a, b]))
        })
        .collect::<Vec<_>>();
    if out.is_empty() {
        return Err("empty exterior window".into());
    }
    Ok(out)
}

struct Panel {
    window: Window,
    degrees: [usize; 2],
    net: Vec<Control>,
}

impl Panel {
    fn new(f: &Field, window: Window, [u, v]: [usize; 2]) -> Result<Self> {
        let id = window.parent;
        let k = &f.knots[id];
        let d = f.degrees[id];
        let [a, b] = tangent_axes(window.axis);
        let shape = std::array::from_fn(|i| k[i].len() - d[i] - 1);
        let fixed = if window.upper {
            shape[window.axis] - 1
        } else {
            0
        };
        let [width, height] = [d[a] + 1, d[b] + 1];
        let mut net = Vec::with_capacity(width * height);
        for i in u..u + width {
            for j in v..v + height {
                let mut at = [0; 3];
                at[window.axis] = fixed;
                at[a] = i;
                at[b] = j;
                let local = index(shape, at);
                let [x, y, z] = f.coefficients[id][local];
                let w = f.geometry[id][local][3];
                net.push([x * w, y * w, z * w, w]);
            }
        }
        let mut work = vec![[0.; 4]; net.len()];
        for (t, (axis, start)) in [(a, u), (b, v)].into_iter().enumerate() {
            let rows = spline::span_bernstein_f64(&k[axis], d[axis], start, window.bounds[t])?;
            let stride = if t == 0 { height } else { 1 };
            for (p, point) in work.iter_mut().enumerate() {
                let row = p / stride % rows.len();
                let first = p - row * stride;
                *point = [0.; 4];
                for (j, &alpha) in rows[row].iter().enumerate() {
                    let h = net[first + j * stride];
                    for l in 0..4 {
                        point[l] += alpha * h[l];
                    }
                }
            }
            std::mem::swap(&mut net, &mut work);
        }
        Ok(Self {
            window,
            degrees: [d[a], d[b]],
            net,
        })
    }

    // Subdivide along the direction with greater variation. In particular
    // a displacement depending on only one parameter needs only a line search.
    fn split(self) -> Result<Option<[Self; 2]>> {
        let [u, v] = self.degrees;
        let mut variation = [0_f64; 2];
        for (i, &h) in self.net.iter().enumerate() {
            let x = project(h);
            for (t, stride) in [v + 1, 1].into_iter().enumerate() {
                if i / stride % (self.degrees[t] + 1) == 0 {
                    continue;
                }
                let y = project(self.net[i - stride]);
                let delta = norm(std::array::from_fn(|j| x[j] - y[j]));
                variation[t] = variation[t].max(delta);
            }
        }
        let t = usize::from(variation[1] > variation[0]);
        let [a, b] = self.window.bounds[t];
        let mid = a.midpoint(b);
        if !(a < mid && mid < b) {
            return Ok(None);
        }
        let (left, right) = bisect_tensor_f64([u, v, 0], &self.net, t)?;
        let child = |bounds, net| {
            let mut window = self.window;
            window.bounds[t] = bounds;
            Self {
                window,
                net,
                degrees: self.degrees,
            }
        };
        Ok(Some([child([a, mid], left), child([mid, b], right)]))
    }
}

struct Pending {
    upper: f64,
    panel: Panel,
}

impl Ord for Pending {
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper.total_cmp(&other.upper)
    }
}
impl PartialOrd for Pending {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Pending {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Pending {}

#[derive(Default)]
struct Search {
    best: Option<(f64, Window, Vector)>,
    pending: BinaryHeap<Pending>,
    remaining: f64,
    splits: usize,
}

impl Search {
    fn resolved(&self, upper: f64) -> bool {
        self.best
            .is_some_and(|(v, _, _)| upper - v <= upper * f64::EPSILON.sqrt())
    }

    fn observe(&mut self, panel: Panel) -> Result<()> {
        // Positive weights give a convex combination of the projected
        // controls. The four corners are attained, the others need not be.
        let mut upper = 0_f64;
        let w = panel.window;
        let [m, n] = panel.degrees;
        for (id, &h) in panel.net.iter().enumerate() {
            let value = norm(project(h));
            if !(h[3] > 0. && h[3].is_finite() && value.is_finite()) {
                return Err("invalid rational displacement control".into());
            }
            upper = upper.max(value);
            let (i, j) = (id / (n + 1), id % (n + 1));
            if (i == 0 || i == m)
                && (j == 0 || j == n)
                && self.best.is_none_or(|(v, _, _)| value > v)
            {
                let [a, b] = tangent_axes(w.axis);
                let mut uvw = [0.; 3];
                uvw[w.axis] = if w.upper { 1. } else { 0. };
                uvw[a] = w.bounds[0][usize::from(i > 0)];
                uvw[b] = w.bounds[1][usize::from(j > 0)];
                self.best = Some((value, w, uvw));
            }
        }
        if self.resolved(upper) || self.pending.len() >= MAX_PENDING {
            self.remaining = self.remaining.max(upper);
        } else {
            self.pending.push(Pending { upper, panel });
        }
        Ok(())
    }

    fn refine(&mut self, budget: usize) -> Result<()> {
        while let Some(Pending { upper, panel }) = self.pending.pop() {
            if self.resolved(upper) || self.splits >= budget {
                self.remaining = self.remaining.max(upper);
                break;
            }
            let Some(children) = panel.split()? else {
                self.remaining = self.remaining.max(upper);
                continue;
            };
            self.splits += 1;
            for child in children {
                self.observe(child)?;
            }
        }
        Ok(())
    }
}

impl Field {
    /// Evaluate only the value. At a declared isolated map zero the
    /// displacement is continuous but the stress has no point value.
    pub fn position_and_displacement(
        &self,
        parent: usize,
        uvw: Vector,
    ) -> Result<(Vector, Vector)> {
        let (span, basis) = self.support(parent, uvw)?;
        let mapped = span.map(basis)?;
        let mut displacement = [0.; 3];
        for (&id, x) in span.ids.iter().zip(mapped.values) {
            for (v, c) in displacement.iter_mut().zip(self.coefficients[parent][id]) {
                *v += c * x;
            }
        }
        let value = norm(displacement);
        if !value.is_finite() || mapped.x.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite displacement witness".into());
        }
        Ok((mapped.x, displacement))
    }

    /// Restrict every exterior face window, including unloaded regions,
    /// to its actual knot spans. Interior portions of parent sides do not
    /// take part. Search the rational displacement norm on the resulting
    /// patches and evaluate its best witness in the original field.
    pub fn exterior_displacement(&self) -> Result<BoundaryPeak> {
        let mut search = Search::default();
        for &w in &self.skin {
            let k = &self.knots[w.parent];
            let d = self.degrees[w.parent];
            let [a, b] = tangent_axes(w.axis);
            let v = portions(&k[b], d[b], w.bounds[1])?;
            for (i, s) in portions(&k[a], d[a], w.bounds[0])? {
                for &(j, t) in &v {
                    let window = Window {
                        bounds: [s, t],
                        ..w
                    };
                    search.observe(Panel::new(self, window, [i, j])?)?;
                }
            }
        }
        search.refine(MAX_SPLITS)?;
        let (best, w, uvw) = search.best.ok_or("no exterior displacement witness")?;
        let (position, displacement) = self.position_and_displacement(w.parent, uvw)?;
        let value = norm(displacement);
        Ok(BoundaryPeak {
            value,
            position,
            displacement,
            parent: w.parent,
            region: w.region,
            uvw,
            upper_estimate: search.remaining.max(best).max(value),
            subdivisions: search.splits,
        })
    }
}

#[cfg(test)]
mod tests;
