//! A simple tangent rail of an extruded span. An uncontrolled zero on
//! any other part of the closed box remains a refusal.
use super::{simple_vertex, verdict, Poly, SimpleVertex, Verdict, Q};
use crate::{
    constraint_system::Ratio as R,
    exact::{
        polynomial as poly,
        spline_tensor::{coordinates, index},
        tensor_jacobian::scaled_jacobian,
        vector::{add3_q, cross3_q, dot3_q, scale3_q},
    },
    nurbs_body::WideNurbsBody,
};
use num_traits::{Signed, Zero};

#[derive(Clone, Debug)]
pub struct SimpleRail {
    pub parent: String,
    /// Free parameter. The other coordinates are fixed at clamped ends.
    pub axis: usize,
    /// Increasing in the free parameter, in the coordinates of the parent.
    pub ends: [[R; 3]; 2],
    pub domain: [[R; 2]; 3],
}

#[derive(Default, Debug)]
pub struct ContactSpans {
    pub vertices: Vec<SimpleVertex>,
    pub rails: Vec<SimpleRail>,
}

type V = [Q; 3];
type H = [Q; 4];

fn difference(a: &H, b: &H) -> V {
    std::array::from_fn(|i| &a[i] / &a[3] - &b[i] / &b[3])
}

// Require a genuine orthogonal extrusion, including every interior pole.
// Comparing endpoints of a span with axial degree one is exact.
fn extrusion(axis: usize, shape: [usize; 3], net: &[H]) -> bool {
    let mut at = [0; 3];
    at[axis] = 1;
    let rise = difference(&net[index(shape, at)], &net[0]);
    if rise.iter().all(Zero::is_zero) {
        return false;
    }
    coordinates(shape).filter(|i| i[axis] == 0).all(|mut i| {
        let p = &net[index(shape, i)];
        i[axis] = 1;
        let q = &net[index(shape, i)];
        p[3] == q[3] && difference(q, p) == rise && dot3_q(&rise, &difference(p, &net[0])).is_zero()
    })
}

// In the common plane determine the circle from the initial tangent
// and chord. Verify its complete homogeneous polynomial identity even
// on a degree-elevated, reweighted or restricted parametric trace.
fn support(trace: &[&H]) -> Option<(V, bool)> {
    let a = trace[0];
    let u = difference(trace[1], a);
    let vv = dot3_q(&u, &u);
    let d = difference(trace.last()?, a);
    if vv.is_zero() || dot3_q(&d, &d).is_zero() {
        return None;
    }
    let n = add3_q(&scale3_q(&d, &vv), &scale3_q(&u, &-dot3_q(&u, &d)));
    let dp = dot3_q(&n, &d);
    if dp.is_zero() {
        return trace
            .iter()
            .all(|p| cross3_q(&u, &difference(p, a)).iter().all(Zero::is_zero))
            .then_some((u, false));
    }
    let r = scale3_q(&n, &(dot3_q(&d, &d) / (&dp + &dp)));
    let center: V = std::array::from_fn(|i| &a[i] / &a[3] + &r[i]);
    let power = |k: usize| {
        poly::bernstein_to_power(&trace.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
    };
    let w = power(3);
    let x = std::array::from_fn(|i| poly::sub(&power(i), &poly::scale(&w, &center[i])));
    (poly::dot3(&x, &x) == poly::scale(&poly::mul(&w, &w), &dot3_q(&r, &r))).then_some((u, true))
}

fn contact(axis: usize, side: [usize; 3], degrees: [usize; 3], net: &[H]) -> bool {
    let rays = |k: usize| {
        let mut i = std::array::from_fn(|j| side[j] * degrees[j]);
        let trace: Vec<_> = (0..=degrees[k])
            .map(|t| {
                i[k] = if side[k] == 0 { t } else { degrees[k] - t };
                &net[index(degrees.map(|x| x + 1), i)]
            })
            .collect();
        support(&trace)
    };
    let (Some((u, a)), Some((v, b))) = (rays((axis + 1) % 3), rays((axis + 2) % 3)) else {
        return false;
    };
    (a || b) && dot3_q(&u, &v).is_positive() && cross3_q(&u, &v).iter().all(Zero::is_zero)
}

// Positive binomial scaling leaves the sign pattern unchanged.
// In inward coordinates s,t the unscaled numerator N is at least
// min(nonzero coefficients) * (1-(1-s)^p (1-t)^q) >= c (s+t).
// In particular no derivative-zero edge can extend to a whole side.
fn simple_rail(degrees: [usize; 3], controls: &[[i128; 4]]) -> Option<(usize, [usize; 3])> {
    if controls.iter().any(|h| h[3] <= 0) {
        return None;
    }
    let (d, c) = scaled_jacobian(degrees, controls).ok()?;
    let n = Poly { d, c };
    for k in 0..3 {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        if degrees[k] != 1 || degrees[i] < 2 || degrees[j] < 2 || d[i] == 0 || d[j] == 0 {
            continue;
        }
        for a in 0..2 {
            for b in 0..2 {
                let mut side = [0; 3];
                side[i] = a;
                side[j] = b;
                if !coordinates(d.map(|p| p + 1)).all(|v| {
                    let c = &n.c[n.index(v[0], v[1], v[2])];
                    if v[i] == a * d[i] && v[j] == b * d[j] {
                        c.is_zero()
                    } else {
                        c.is_positive()
                    }
                }) {
                    continue;
                }
                let net: Vec<_> = controls
                    .iter()
                    .map(|h| h.map(|x| Q::from_integer(x.into())))
                    .collect();
                if extrusion(k, degrees.map(|v| v + 1), &net) && contact(k, side, degrees, &net) {
                    return Some((k, side));
                }
            }
        }
    }
    None
}

/// Certify the closed spans of the actual rational geometry. This
/// classifies the singular set independently of material, analysis
/// space, quadrature and boundary coverage.
pub fn certify_contact_spans(body: &WideNurbsBody) -> Result<ContactSpans, &'static str> {
    classify(body, true)
}

pub(super) fn classify(
    body: &WideNurbsBody,
    allow_rails: bool,
) -> Result<ContactSpans, &'static str> {
    let mut out = ContactSpans::default();
    for p in &body.parents {
        for cell in p.extract_bezier().map_err(|_| "span extraction")? {
            let b = cell.block;
            let controls = b.controls;
            match verdict(b.degrees, &controls, &[]) {
                Verdict::Certified => continue,
                Verdict::Negative(_) => return Err("negative span Jacobian"),
                Verdict::Inconclusive => (),
            }
            if let Some(at) = simple_vertex(b.degrees, &controls) {
                out.vertices.push(SimpleVertex {
                    parent: p.id.clone(),
                    point: std::array::from_fn(|a| cell.domain[a][at[a]]),
                    domain: cell.domain,
                });
                continue;
            }
            if !allow_rails {
                return Err("unresolved or nonsimple span singularity");
            }
            let (axis, side) = simple_rail(b.degrees, &controls)
                .ok_or("unresolved or nonsimple span singularity")?;
            let ends = std::array::from_fn(|k| {
                std::array::from_fn(|a| cell.domain[a][if a == axis { k } else { side[a] }])
            });
            for a in 0..3 {
                if a != axis
                    && ends[0][a]
                        != p.knots[a][if side[a] == 0 {
                            p.degrees[a]
                        } else {
                            p.shape[a]
                        }]
                {
                    return Err("interior contact rail");
                }
            }
            out.rails.push(SimpleRail {
                parent: p.id.clone(),
                axis,
                ends,
                domain: cell.domain,
            });
        }
    }
    Ok(out)
}
