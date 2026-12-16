//! The treated spans of one support parent, composed on its current map.
//!
//! In each span of w inside the treatment interval the parent's map is
//! `(X1, Y1, Z1, W1)` with a separable weight `W1 = W(u, v) Q(t)` (`W` the
//! planar section weight; `Q = 1` on a plain extrusion span, the product of
//! the earlier profile weights on a span already treated from this cap).
//! With the new treatment's exact profile `(q, p, h)` restricted to the span,
//! the linear height `z_l`, the homogeneous direction `W D` and the
//! localization `S = W sigma` of the treated contour, the new map is
//!
//! `X = q X1 + p Q (W Dx)`, `Y = q Y1 + p Q (W Dy)`,
//! `Z = q Z1 + Q S (h - q z_l)`, `W = q W1`.
//!
//! On a plain span this is the single-treatment map; on a treated span it is
//! the localized product map of S2 (`X Q' + sum_g W D_g p_g prod q_h`), so
//! treatments of different contours of one cap compose in any order. Spans
//! outside the interval are kept (exact degree elevation only).

use super::contour::{q, Extrusion};
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::exact::polynomial::{self as poly, Polynomial};
use crate::nurbs_volume::NurbsVolume;
use crate::section_patches::caps::CapTreatment;

type Result<T> = std::result::Result<T, &'static str>;

/// The edited parent and the treatment interval in w.
pub(super) struct Composed {
    pub(super) volume: NurbsVolume,
    /// The treatment's inner w (a span joint of the new parent).
    pub(super) w_split: Q,
    /// `[w_split, w_cap]` ordered.
    pub(super) range: [Q; 2],
}

/// Insert the treatment height as a C0 joint of w (exact knot insertion).
pub(super) fn split_at(e: Extrusion, w: &Q) -> Result<Extrusion> {
    if e.w_breaks.contains(w) {
        return Ok(e);
    }
    let knot = crate::nurbs_body::geometry::stored(w)?;
    let parent = e
        .parent
        .insert_knot(2, knot, e.parent.degrees[2])
        .map_err(|_| "native_cap_knot_insertion")?;
    Extrusion::read(&parent)
}

/// Bernstein row along w of control column `(i, j)`, span `s`.
fn column(e: &Extrusion, i: usize, j: usize, s: usize) -> [Vec<Q>; 4] {
    let pw = e.parent.degrees[2];
    std::array::from_fn(|m| {
        (0..=pw)
            .map(|k| q(e.control(i, j, s * pw + k)[m]))
            .collect()
    })
}

/// `Q(t)` of a span with `W1 = W Q`, checked on every column.
fn weight_factor(e: &Extrusion, s: usize) -> Result<Vec<Q>> {
    let pw = e.parent.degrees[2];
    let w00 = q(e.control(0, 0, e.k0())[3]);
    let factor: Vec<Q> = (0..=pw)
        .map(|k| q(e.control(0, 0, s * pw + k)[3]) / &w00)
        .collect();
    for i in 0..e.parent.shape[0] {
        for j in 0..e.parent.shape[1] {
            let w = q(e.control(i, j, e.k0())[3]);
            for (k, f) in factor.iter().enumerate() {
                if q(e.control(i, j, s * pw + k)[3]) != &w * f {
                    return Err("native_cap_weight_not_separable");
                }
            }
        }
    }
    Ok(factor)
}

/// Compose the treatment on the spans of `[w_split, w_cap]`; `field[i sv +
/// j]` is `(W Dx, W Dy, W sigma)` at planar control `(i, j)`.
pub(super) fn compose(
    e: &Extrusion,
    field: &[[Q; 3]],
    upper: bool,
    operation: EdgeOperation,
    w_split: &Q,
    physical_chamfer: bool,
    small: Option<&Q>,
) -> Result<Composed> {
    let [a, b] = super::sizes(operation)?;
    let z_cap = e.z[usize::from(upper)].clone();
    let own = if upper {
        [&z_cap - &b, z_cap.clone()]
    } else {
        [z_cap.clone(), &z_cap + &b]
    };
    let cap = CapTreatment {
        contour: String::new(),
        upper,
        operation,
    };
    let [qq, pp, hh] = crate::section_patches::cap_parent::profile(&cap, &own)?;
    let w_cap = e.w_breaks[if upper { e.w_breaks.len() - 1 } else { 0 }].clone();
    let range = if upper {
        [w_split.clone(), w_cap]
    } else {
        [w_cap, w_split.clone()]
    };
    let spans = e.w_breaks.len() - 1;
    let (nu, nv) = (e.parent.shape[0], e.parent.shape[1]);
    // Per span: None (kept) or the span's column-independent factors.
    struct Factors {
        q: Polynomial,
        pq: Polynomial,
        a: Polynomial,
    }
    let mut shared: Vec<Option<super::unequal::Segment>> = (0..spans).map(|_| None).collect();
    let mut factors: Vec<Option<Factors>> = Vec::with_capacity(spans);
    for s in 0..spans {
        let (w0, w1) = (&e.w_breaks[s], &e.w_breaks[s + 1]);
        if w0 < &range[0] || w1 > &range[1] {
            factors.push(None);
            continue;
        }
        let (z0, z1) = (e.z_of(w0), e.z_of(w1));
        if let Some(r) = small {
            use num_traits::Signed;
            shared[s] = Some(super::unequal::segment(
                &(&z0 - &z_cap).abs(),
                &(&z1 - &z_cap).abs(),
                r,
                &b,
            )?);
            factors.push(None);
            continue;
        }
        let (ta, tb) = ((&z0 - &own[0]) / &b, (&z1 - &own[0]) / &b);
        let restrict = |c: &[Q]| -> Result<Polynomial> {
            Ok(poly::bernstein_to_power(&poly::restrict_bernstein(
                c, &ta, &tb,
            )?))
        };
        let (q_s, p_s, h_s) = (restrict(&qq)?, restrict(&pp)?, restrict(&hh)?);
        let big_q = poly::bernstein_to_power(&weight_factor(e, s)?);
        let zl: Polynomial = vec![z0.clone(), &z1 - &z0];
        factors.push(Some(Factors {
            pq: poly::mul(&p_s, &big_q),
            a: poly::mul(&big_q, &poly::sub(&h_s, &poly::mul(&q_s, &zl))),
            q: q_s,
        }));
    }
    // Power-basis rows of every column and span.
    let mut rows: Vec<Vec<[Polynomial; 4]>> = Vec::with_capacity(nu * nv);
    let mut degree = e.parent.degrees[2].max(1);
    for i in 0..nu {
        for j in 0..nv {
            let [hx, hy, s] = &field[i * nv + j];
            let mut col = Vec::with_capacity(spans);
            for (span, f) in factors.iter().enumerate() {
                let [x1, y1, z1, w1] = column(e, i, j, span).map(|c| poly::bernstein_to_power(&c));
                let row = if let Some(seg) = &shared[span] {
                    let w = q(e.control(i, j, e.k0())[3]);
                    let target = poly::scale(&seg.weight, &w);
                    let factor = if w1 == target {
                        vec![q(1)]
                    } else if w1 == vec![w.clone()] {
                        seg.weight.clone()
                    } else {
                        return Err("unequal_round_gauge");
                    };
                    let z = poly::mul(&factor, &z1);
                    let height = poly::add(
                        &poly::scale(&seg.weight, &z_cap),
                        &poly::scale(&seg.depth, &q(if upper { -1 } else { 1 })),
                    );
                    let diff = poly::sub(&height, &poly::scale(&z, &w.recip()));
                    let offset = poly::mul(&seg.offset, &seg.weight);
                    [
                        poly::add(&poly::mul(&factor, &x1), &poly::scale(&offset, hx)),
                        poly::add(&poly::mul(&factor, &y1), &poly::scale(&offset, hy)),
                        poly::add(&z, &poly::scale(&diff, s)),
                        target,
                    ]
                } else {
                    match f {
                        None => [x1, y1, z1, w1],
                        Some(f) => {
                            // On an existing circular meridian the physical height is
                            // rational. Use its homogeneous numerator to intersect
                            // the chamfer plane, rather than the linear span height.
                            let offset = if physical_chamfer {
                                let z_start = &own[usize::from(!upper)];
                                let delta = poly::sub(&z1, &poly::scale(&w1, z_start));
                                let slope = if upper { &a / &b } else { -&a / &b };
                                poly::scale(&delta, &(slope / q(e.control(i, j, e.k0())[3])))
                            } else {
                                f.pq.clone()
                            };
                            [
                                poly::add(&poly::mul(&f.q, &x1), &poly::scale(&offset, hx)),
                                poly::add(&poly::mul(&f.q, &y1), &poly::scale(&offset, hy)),
                                poly::add(&poly::mul(&f.q, &z1), &poly::scale(&f.a, s)),
                                poly::mul(&f.q, &w1),
                            ]
                        }
                    }
                };
                degree = row.iter().map(poly::degree).fold(degree, usize::max);
                col.push(row);
            }
            rows.push(col);
        }
    }
    let mut controls: Vec<[Q; 4]> = Vec::with_capacity(nu * nv * (degree * spans + 1));
    for col in &rows {
        let mut previous: Option<[Q; 4]> = None;
        for row in col {
            let bern: Vec<Vec<Q>> = row
                .iter()
                .map(|p| poly::power_to_bernstein(p, degree))
                .collect::<Result<_>>()?;
            for k in 0..=degree {
                let c = [0, 1, 2, 3].map(|m| bern[m][k].clone());
                if k == 0 {
                    if let Some(p) = previous.take() {
                        // Consecutive spans share their joint exactly.
                        if p != c {
                            return Err("native_cap_span_joint");
                        }
                        continue;
                    }
                }
                if k == degree {
                    previous = Some(c.clone());
                }
                controls.push(c);
            }
        }
    }
    let mut w_knots = Vec::new();
    for (n, kn) in e.w_breaks.iter().enumerate() {
        let times = if n == 0 || n + 1 == e.w_breaks.len() {
            degree + 1
        } else {
            degree
        };
        let k = crate::nurbs_body::geometry::stored(kn)?;
        w_knots.extend(std::iter::repeat_n(k, times));
    }
    let volume = NurbsVolume {
        id: e.parent.id.clone(),
        degrees: [e.parent.degrees[0], e.parent.degrees[1], degree],
        knots: [
            e.parent.knots[0].clone(),
            e.parent.knots[1].clone(),
            w_knots,
        ],
        shape: [nu, nv, degree * spans + 1],
        controls: crate::exact::vector::encode_homogeneous_q(&controls)
            .or_else(|err| {
                if err != "rational homogeneous net exceeds i64" {
                    return Err(err);
                }
                interior_gauge(
                    &controls,
                    [nu, nv, degree * spans + 1],
                    &range,
                    &e.w_breaks,
                    degree,
                )
            })
            .map_err(|_| "native_cap_exceeds_native_integers")?,
    };
    volume.validate().map_err(|_| "native_cap_invalid_parent")?;
    Ok(Composed {
        volume,
        w_split: w_split.clone(),
        range,
    })
}

/// Interior Coons coefficients are construction choices. When their
/// denominators overflow the common integer gauge, keep the exact weights,
/// all six traces and every untouched span. Only the strict interior of
/// the treatment may move. The caller must certify this actual net.
fn interior_gauge(
    controls: &[[Q; 4]],
    [nu, nv, nw]: [usize; 3],
    range: &[Q; 2],
    breaks: &[Q],
    degree: usize,
) -> Result<Vec<[i64; 4]>> {
    let index = |t: &Q| {
        breaks
            .iter()
            .position(|v| v == t)
            .map(|k| k * degree)
            .ok_or("native_cap_interval")
    };
    let (a, b) = (index(&range[0])?, index(&range[1])?);
    let free = |k: usize| {
        let (u, v, w) = (k / (nv * nw), k / nw % nv, k % nw);
        0 < u && u + 1 < nu && 0 < v && v + 1 < nv && a < w && w < b
    };
    let mut skeleton = controls.to_vec();
    for (k, h) in skeleton.iter_mut().enumerate() {
        if free(k) {
            h[..3].fill(q(0));
        }
    }
    let net = crate::exact::vector::encode_homogeneous_q(&skeleton)?;
    let bound = super::super::caps::approx();
    let mut compact = net.into_iter().map(|row| row.map(q)).collect::<Vec<_>>();
    for (k, c) in compact.iter_mut().enumerate() {
        if free(k) {
            let weight = c[3].clone();
            let factor = &weight / &controls[k][3];
            for (dst, src) in c[..3].iter_mut().zip(&controls[k]) {
                *dst = crate::exact::vector::compact_coordinate(&(src * &factor), &weight, &bound)?;
            }
        }
    }
    crate::exact::vector::encode_homogeneous_q(&compact)
}

#[cfg(test)]
mod storage_tests {
    use super::*;
    use crate::exact::vector::encode_homogeneous_q;
    use num_traits::{Signed, Zero};

    #[test]
    fn interior_retry_preserves_weights_traces_and_other_spans() {
        let mut seed = 0xc1ff_22c7_70cf_u64;
        let mut sample = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as i64
        };
        let breaks = [q(0), q(1) / q(2), q(1)];
        let bound = super::super::super::caps::approx();
        let delta = q(1) / (q(i64::MAX) + q(2));
        for turn in 0..52 {
            let tx = sample() % 101 - 50;
            let ty = sample() % 91 - 45;
            let scale = 1 + sample() % 11;
            let top = turn % 2;
            let mut net = vec![];
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..5 {
                        let (u, v) = [(i, j), (-j, i), (-i, -j), (j, -i)][turn % 4];
                        let w = 1 + i + j;
                        net.push([
                            q((tx + u * scale) * w),
                            q((ty + v * scale) * w),
                            q(k * scale * w),
                            q(w),
                        ]);
                    }
                }
            }
            let free = 21 + top * 2;
            net[free][0] += q(1) / q(3) + &delta;
            let range = [breaks[top].clone(), breaks[top + 1].clone()];
            assert!(encode_homogeneous_q(&net).is_err());
            let out = interior_gauge(&net, [3, 3, 5], &range, &breaks, 2).unwrap();
            for (k, c) in out.iter().enumerate() {
                let h = &net[k];
                assert_eq!(q(c[3]) * &net[0][3], q(out[0][3]) * &h[3]);
                for axis in 0..3 {
                    let diff = (q(c[axis]) / q(c[3]) - &h[axis] / &h[3]).abs();
                    if k == free {
                        assert!(diff * q(2) <= bound);
                    } else {
                        assert!(diff.is_zero());
                    }
                }
            }
            // Identical excess on a protected trace must never be rounded.
            net[free - 5][0] += &delta;
            assert!(interior_gauge(&net, [3, 3, 5], &range, &breaks, 2).is_err());
        }
    }
}
