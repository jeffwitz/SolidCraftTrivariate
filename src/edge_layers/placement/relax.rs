//! Tangential placement proposal. No floating point value is a certificate.
//! Each move is quantised in a local orthonormal frame and checked again
//! with the original rational plane, profile and closed-span predicates.
use super::{profiles::Profiles, *};
use crate::{
    exact::{
        spline_tensor,
        vector::{cross3_f64, dot3_f64},
    },
    nurbs_volume::WideNurbsVolume,
};
use num_traits::ToPrimitive;
type V = [f64; 3];

struct Corner {
    cols: [V; 3],
    deriv: Vec<(usize, V)>,
    target: f64,
}

fn plus(a: V, b: V, k: f64) -> V {
    from_fn(|i| a[i] + k * b[i])
}

impl Corner {
    fn adjust(&self, delta: &mut [V], projections: &[Projector]) -> bool {
        let mut cols = self.cols;
        for &(v, d) in &self.deriv {
            for a in 0..3 {
                cols[a] = plus(cols[a], delta[v], d[a]);
            }
        }
        let cof: [V; 3] = from_fn(|a| cross3_f64(cols[(a + 1) % 3], cols[(a + 2) % 3]));
        let det = dot3_f64(cols[0], cof[0]);
        if det >= self.target {
            return false;
        }
        let mut norm = 0.;
        let mut grads = vec![];
        for &(v, d) in &self.deriv {
            let raw: V = from_fn(|a| dot3_f64(d, from_fn(|i| cof[i][a])));
            let g: V = from_fn(|a| dot3_f64(raw, projections[v][a]));
            norm += dot3_f64(g, g);
            grads.push((v, g));
        }
        if norm > 0. {
            for (v, g) in grads {
                delta[v] = plus(delta[v], g, (self.target - det) / norm);
            }
        }
        true
    }
}

// A free end of a straight segment adjacent to an arc influences only
// the part beyond the contact. Differentiate the same Boolean sum as
// tensor::parent, holding the selected profile controls fixed.
fn stencil(
    c: Cell,
    p: &Profiles,
    axes: &[tensor::Axis; 3],
    net: &WideNurbsVolume,
    at: [usize; 3],
) -> [f64; 8] {
    let t: [f64; 3] = from_fn(|a| axes[a].sites[at[a]].to_f64().unwrap());
    let h = net.controls[spline_tensor::index(net.shape, at)];
    let scale = net.controls[0][3] as f64 / h[3] as f64;
    from_fn(|i| {
        let w: V = from_fn(|a| if i & (1 << a) == 0 { 1. - t[a] } else { t[a] });
        let mut b = w[0] * w[1] * w[2];
        for a in 0..3 {
            let u = c[i ^ (1 << a)];
            if p.arcs.contains_key(&(key([c[i], u]), u)) {
                let d = p.denominator as f64;
                let fraction = ((d * w[a] - 1.) / (d - 1.)).max(0.);
                b += (fraction - w[a]) * w[(a + 1) % 3] * w[(a + 2) % 3];
            }
        }
        scale * b
    })
}

fn corners(
    c: Cell,
    p: &Profiles,
    net: &WideNurbsVolume,
    frame: &[Point3; 3],
    out: &mut Vec<Corner>,
) -> Result<()> {
    let axes = from_fn(|a| tensor::Axis::new(&c, a, p));
    let spans = from_fn(|a| (net.shape[a] - 1) / net.degrees[a]);
    for span in spline_tensor::coordinates(spans) {
        for side in spline_tensor::coordinates([2; 3]) {
            let at: [usize; 3] = from_fn(|a| (span[a] + side[a]) * net.degrees[a]);
            let idx = |pos| net.controls[spline_tensor::index(net.shape, pos)];
            let base = idx(at);
            let d = stencil(c, p, &axes, net, at);
            let mut deriv = [[0.; 3]; 8];
            let mut cols = [[0.; 3]; 3];
            let mut norm = 1.;
            for a in 0..3 {
                let mut next = at;
                next[a] = next[a] + 1 - 2 * side[a];
                let sign = 1. - 2. * side[a] as f64;
                let b = stencil(c, p, &axes, net, next);
                for i in 0..8 {
                    deriv[i][a] = sign * (b[i] - d[i]);
                }
                let h = idx(next);
                if h[3] <= 0 || base[3] <= 0 {
                    return Err("nonpositive placement weight");
                }
                let dir = from_fn(|i| {
                    Q::new(h[i].into(), h[3].into()) - Q::new(base[i].into(), base[3].into())
                });
                cols[a] = from_fn(|i| sign * dot(&frame[i], &dir).to_f64().unwrap());
                norm *= dot3_f64(cols[a], cols[a]).sqrt();
            }
            // Aim for clearance at span corners, not a pass threshold.
            out.push(Corner {
                cols,
                deriv: c.into_iter().zip(deriv).collect(),
                target: norm / 8.,
            });
        }
    }
    Ok(())
}

// Work in the narrowest orthonormal frame provided by a selected edge.
// This also avoids introducing long products of denominators when one of
// the two supports is a translated rational arc.
fn frame(s: &Stock, plan: &Plan) -> [Point3; 3] {
    plan.sites
        .keys()
        .map(|e| {
            let faces = &s.topology.boundary[e];
            let (a, b) = (s.outward(&faces[0], e[0]), s.outward(&faces[1], e[0]));
            let c = cross(&a, &b);
            [a, b, c]
        })
        .filter(|f| f.iter().all(|n| dot(n, n).is_one()))
        .min_by_key(|frame| {
            frame
                .iter()
                .flatten()
                .map(|x| x.denom().bits())
                .sum::<u64>()
        })
        .unwrap_or_else(|| from_fn(|i| from_fn(|j| if i == j { Q::one() } else { Q::zero() })))
}

type Projector = [[f64; 3]; 3];

/// Project the three frame axes onto the common tangent space at each
/// vertex. A per-axis mask loses the diagonal slide along a bevel. For
/// a new normal n, subtract the rank-one projector onto P n from P.
/// Redundant constraints have P n = 0, including coplanar split faces.
fn slides(s: &Stock, plan: &Plan, p: &Profiles, frame: &[Point3; 3]) -> Vec<[Point3; 3]> {
    let mut axes = vec![frame.clone(); p.vertices.len()];
    for (f, n) in &s.normals {
        for &v in f {
            let d = from_fn(|a| dot(n, &axes[v][a]));
            let norm = dot(&d, &d);
            if norm.is_zero() {
                continue;
            }
            let col = from_fn(|a| dot(&d, &from_fn(|b| axes[v][b][a].clone())));
            for a in 0..3 {
                axes[v][a] = difference(&axes[v][a], &mul(&col, &(&d[a] / &norm)));
            }
        }
    }
    // A profile or a circular edge fixes its endpoints.
    for &v in plan.joints.keys().chain(p.angular.keys().flatten()) {
        axes[v] = from_fn(|_| from_fn(|_| Q::zero()));
    }
    axes
}

// Opposite partial-face stations may introduce mutually prime denominators
// into the *interior* of a prism. Propose a common dyadic lattice only if
// storage overflows. Nothing on an angular edge or a joint moves. Elsewhere
// each step is tangent to every incident plane, and every neighbouring cell
// reads the same vertex. The original trace and orientation checks still run.
pub(super) fn regrid(s: &Stock, plan: &Plan, p: &mut Profiles, r: &Q) -> Result<()> {
    let frame = frame(s, plan);
    let free = slides(s, plan, p, &frame);
    let anchor = p
        .angular
        .values()
        .next()
        .map(|t| t.centre.clone())
        .unwrap_or_else(|| s.view.points[plan.sites.keys().next().unwrap()[0]].clone());
    let quantum = r * fraction(1, 1 << 20);
    for (pt, axes) in p.vertices.iter_mut().zip(free) {
        let d = difference(pt, &anchor);
        for (u, movable) in frame.iter().zip(axes) {
            if *u == movable {
                let t = dot(u, &d);
                let shift = (&t / &quantum).round() * &quantum - t;
                *pt = add(pt, &mul(u, &shift));
            }
        }
    }
    p.check(s)
}

pub(super) fn improve(
    s: &Stock,
    plan: &Plan,
    p: &mut Profiles,
    nets: &[WideNurbsVolume],
    r: &Q,
) -> Result<Option<Set<usize>>> {
    let frame = frame(s, plan);
    let mut corners_all = vec![];
    for (&c, net) in s.view.cells.iter().zip(nets) {
        corners(c, p, net, &frame, &mut corners_all)?;
    }
    let runout = plan
        .joints
        .values()
        .any(|j| matches!(j, Joint::Runout { .. }));
    if corners_all.iter().all(|k| {
        let d = dot3_f64(k.cols[0], cross3_f64(k.cols[1], k.cols[2]));
        d > 0. || (runout && d == 0.)
    }) {
        return Ok(None);
    }
    let tangents = slides(s, plan, p, &frame);
    let projections: Vec<Projector> = tangents
        .iter()
        .map(|vs| from_fn(|a| from_fn(|b| dot(&vs[a], &frame[b]).to_f64().unwrap())))
        .collect();
    let mut delta = vec![[0.; 3]; p.vertices.len()];
    // Cylindrical edges fix extra vertices, leaving fewer search directions.
    let iterations = if p.angular.is_empty() { 64 } else { 512 };
    for _ in 0..iterations {
        let mut moved = false;
        for k in &corners_all {
            moved |= k.adjust(&mut delta, &projections);
        }
        if !moved {
            break;
        }
    }
    let quantum = r * fraction(1, 1 << 12);
    let mut moved = Set::new();
    for (id, (pt, d)) in p.vertices.iter_mut().zip(delta).enumerate() {
        for a in 0..3 {
            let steps = (d[a] / quantum.to_f64().unwrap())
                .round()
                .to_i64()
                .ok_or("unbounded layer displacement")?;
            if steps != 0 {
                moved.insert(id);
                // Quantisation can break an oblique constraint. Reapply the
                // exact projection to the rounded increment before assembly.
                *pt = add(pt, &mul(&tangents[id][a], &(&quantum * fraction(steps, 1))));
            }
        }
    }
    Ok(Some(moved))
}
