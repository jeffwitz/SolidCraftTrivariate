//! A single on-grid Bézier contact with a closed-interval distance proof.
use super::*;
use crate::exact::polynomial::{bernstein_to_power, certify_strict_positive_bernstein};

/// Try a compact polynomial approximant on the entire source parameter domain.
/// An accepted net is certified *after* grid rounding. This bound concerns
/// distance to the material-side offset; intersections and volume assembly are
/// obligations of the caller.
pub fn compact_planar_bezier(
    request: &ApproximationRequest,
    max_degree: usize,
) -> Result<ApproximationSpan, ApproximationRefusal> {
    let source = source_data(request)?;
    let eps = rational(request.max_deviation_mm)?;
    let quantum = rational(QUANTUM)?;
    // Match the present normal-band product representation budget.
    if !(1..=12).contains(&max_degree) {
        return Err(ApproximationRefusal::InvalidRequest);
    }
    for n in 1..=max_degree {
        let mut sample = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let at = Q::new(i.into(), n.into());
            let e = endpoint(&source, &at)?;
            sample.push([e.grid_x, e.grid_y]);
        }
        let x = interpolated_grid(&sample, 0)?;
        let y = interpolated_grid(&sample, 1)?;
        let q_num = i64::try_from(QUANTUM.numerator)
            .map_err(|_| ApproximationRefusal::CoefficientOverflow)?;
        let q_den = i64::try_from(QUANTUM.denominator)
            .map_err(|_| ApproximationRefusal::CoefficientOverflow)?;
        let controls = x
            .iter()
            .zip(&y)
            .map(|(x, y)| {
                Ok([
                    x.checked_mul(q_num)
                        .ok_or(ApproximationRefusal::CoefficientOverflow)?,
                    y.checked_mul(q_num)
                        .ok_or(ApproximationRefusal::CoefficientOverflow)?,
                    0,
                    q_den,
                ])
            })
            .collect::<Result<Vec<_>, ApproximationRefusal>>()?;
        let power = |grid: &[i64]| {
            bernstein_to_power(
                &grid
                    .iter()
                    .map(|&v| &quantum * BigInt::from(v))
                    .collect::<Vec<_>>(),
            )
        };
        if certify(&source, &power(&x), &power(&y), &eps, request.max_depth)? {
            return Ok(ApproximationSpan {
                controls,
                degree: n,
                interval: request.interval,
                error_bound_mm: request.max_deviation_mm,
            });
        }
    }
    Err(ApproximationRefusal::ErrorBudgetExceeded)
}

/// A parent contact needs the same denominator as its source after degree
/// elevation. Fit the numerator on that basis and certify after rounding.
pub(crate) fn compact_parent_contact(
    request: &ApproximationRequest,
    max_degree: usize,
) -> Result<ApproximationSpan, ApproximationRefusal> {
    if request
        .source
        .controls
        .windows(2)
        .all(|p| p[0][3] == p[1][3])
    {
        return compact_planar_bezier(request, max_degree);
    }
    let data = source_data(request)?;
    let eps = rational(request.max_deviation_mm)?;
    let quantum = rational(QUANTUM)?;
    let max = max_degree.min(12);
    let trials = (request.source.degree..=max)
        .map(|n| (n, false))
        .chain((request.source.degree <= max).then_some((max, true)));
    for (n, clustered) in trials {
        let w =
            power_to_bernstein(&data.w, n).map_err(|_| ApproximationRefusal::ArithmeticFailure)?;
        let nodes: Vec<_> = (0..=n)
            .map(|i| {
                let t = Q::new(i.into(), n.into());
                if !clustered {
                    t
                } else if i * 2 <= n {
                    &t * &t + &t * &t
                } else {
                    let q = Q::one() - t;
                    Q::one() - &q * &q - &q * &q
                }
            })
            .collect();
        let mut samples: [Vec<Q>; 2] = Default::default();
        for at in &nodes {
            let e = endpoint(&data, at)?;
            let weight = evaluate(&data.w, at);
            samples[0].push(&weight * e.grid_x);
            samples[1].push(&weight * e.grid_y);
        }
        let [x, y] = samples.map(|s| {
            if clustered {
                interpolate_at(&nodes, s)
            } else {
                interpolate(s)
            }
        });
        let (x, y) = (x?, y?);
        let candidate: Vec<_> = (0..=n)
            .map(|i| {
                let quantize = |a: &Q| (a / &w[i]).round() * &quantum * &w[i];
                [quantize(&x[i]), quantize(&y[i]), Q::zero(), w[i].clone()]
            })
            .collect();
        let displacement = |a: usize, source: &Polynomial| {
            sub(
                &bernstein_to_power(&candidate.iter().map(|p| p[a].clone()).collect::<Vec<_>>()),
                source,
            )
        };
        if certify_displacement(
            &data,
            displacement(0, &data.x),
            displacement(1, &data.y),
            &eps,
            request.max_depth,
        )? {
            let controls = crate::exact::vector::encode_homogeneous_q(&candidate)
                .map_err(|_| ApproximationRefusal::CoefficientOverflow)?;
            return Ok(ApproximationSpan {
                controls,
                degree: n,
                interval: request.interval,
                error_bound_mm: request.max_deviation_mm,
            });
        }
    }
    Err(ApproximationRefusal::ErrorBudgetExceeded)
}

/// Exact Newton interpolation at distinct nodes. Concentrating nodes towards
/// the ends of the interval controls endpoint oscillation in a compact fit.
/// The subsequent Bernstein certificate decides acceptance independently.
fn interpolate_at(nodes: &[Q], mut divided: Vec<Q>) -> Result<Vec<Q>, ApproximationRefusal> {
    let n = nodes.len() - 1;
    let mut basis = vec![Q::one()];
    let mut result = vec![Q::zero()];
    for j in 0..=n {
        result = add(&result, &scale(&basis, &divided[0]));
        if j < n {
            divided = divided
                .windows(2)
                .enumerate()
                .map(|(i, d)| (&d[1] - &d[0]) / (&nodes[i + j + 1] - &nodes[i]))
                .collect();
            basis = mul(&basis, &vec![-nodes[j].clone(), Q::one()]);
        }
    }
    power_to_bernstein(&result, n).map_err(|_| ApproximationRefusal::ArithmeticFailure)
}

/// Newton's forward interpolation on the nodes i/n. All nodes already lie
/// on the storage grid, so conversion and rounding preserve both endpoints.
fn interpolated_grid(
    samples: &[[BigInt; 2]],
    axis: usize,
) -> Result<Vec<i64>, ApproximationRefusal> {
    interpolate(
        samples
            .iter()
            .map(|p| Q::from_integer(p[axis].clone()))
            .collect(),
    )?
    .iter()
    .map(|v| {
        v.round()
            .to_integer()
            .to_i64()
            .ok_or(ApproximationRefusal::CoefficientOverflow)
    })
    .collect()
}

fn interpolate(mut differences: Vec<Q>) -> Result<Vec<Q>, ApproximationRefusal> {
    let n = differences.len() - 1;
    let mut basis = vec![Q::one()];
    let mut polynomial = vec![Q::zero()];
    for j in 0..=n {
        polynomial = add(&polynomial, &scale(&basis, &differences[0]));
        if j != n {
            differences = differences.windows(2).map(|p| &p[1] - &p[0]).collect();
            // binom(n*t,j+1) = binom(n*t,j)*(n*t-j)/(j+1).
            basis = mul(
                &basis,
                &vec![
                    Q::new(-BigInt::from(j), (j + 1).into()),
                    Q::new(n.into(), (j + 1).into()),
                ],
            );
        }
    }
    power_to_bernstein(&polynomial, n).map_err(|_| ApproximationRefusal::ArithmeticFailure)
}

fn certify(
    data: &SourceData,
    ox: &Polynomial,
    oy: &Polynomial,
    eps: &Q,
    depth: usize,
) -> Result<bool, ApproximationRefusal> {
    // E/w is the vector from the rational source X/w to the stored contact.
    let ex = sub(&mul(ox, &data.w), &data.x);
    let ey = sub(&mul(oy, &data.w), &data.y);
    certify_displacement(data, ex, ey, eps, depth)
}

// The displacement from source to contact is (ex, ey) / data.w.
fn certify_displacement(
    data: &SourceData,
    ex: Polynomial,
    ey: Polynomial,
    eps: &Q,
    depth: usize,
) -> Result<bool, ApproximationRefusal> {
    let tangent = add(&mul(&data.dx, &ex), &mul(&data.dy, &ey));
    let normal = scale(
        &sub(&mul(&data.dx, &ey), &mul(&data.dy, &ex)),
        &data.side_sign,
    );
    let den2 = mul(&data.speed_sq, &mul(&data.w, &data.w));
    let half = eps / BigInt::from(2);
    // Keep a negative lower radius out of a squared signed inequality.
    let lower = (&data.d - &half).max(Q::zero());
    let upper = &data.d + &half;
    let normal2 = mul(&normal, &normal);
    let gates = [
        data.speed_sq.clone(),
        normal,
        sub(&normal2, &scale(&den2, &(&lower * &lower))),
        sub(&scale(&den2, &(&upper * &upper)), &normal2),
        sub(&scale(&den2, &(&half * &half)), &mul(&tangent, &tangent)),
    ];
    for g in gates {
        let b = power_to_bernstein(&g, degree(&g))
            .map_err(|_| ApproximationRefusal::ArithmeticFailure)?;
        if certify_strict_positive_bernstein(&b, MAX_APPROX_NODES, depth.min(MAX_APPROX_DEPTH))
            .is_err()
        {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::edge_ops::offset::OffsetSide;

    #[test]
    fn signed_distance_proof_rejects_opposite_side_and_longitudinal_drift() {
        let q = |v: i64| Q::from_integer(v.into());
        let measure = |v: i128| RationalMeasure {
            numerator: v,
            denominator: 1,
        };
        let request = ApproximationRequest {
            source: RationalBezierSpan {
                degree: 1,
                controls: vec![[0, 0, 0, 1], [4, 0, 0, 1]],
            },
            side: OffsetSide::Left,
            distance_mm: measure(1),
            max_deviation_mm: APPROX,
            max_depth: 10,
            interval: [measure(0), measure(1)],
        };
        let source = source_data(&request).unwrap();
        let eps = rational(APPROX).unwrap();
        assert!(certify(&source, &vec![q(0), q(4)], &vec![q(1)], &eps, 10).unwrap());
        assert!(!certify(&source, &vec![q(0), q(4)], &vec![q(-1)], &eps, 10).unwrap());
        assert!(!certify(&source, &vec![q(1), q(4)], &vec![q(1)], &eps, 10).unwrap());
    }

    #[test]
    fn varying_positive_weights_use_the_rational_hodograph() {
        let measure = |v: i128| RationalMeasure {
            numerator: v,
            denominator: 1,
        };
        let request = ApproximationRequest {
            source: RationalBezierSpan {
                degree: 2,
                controls: vec![[0, 0, 0, 1], [2, 4, 0, 2], [5, 1, 0, 1]],
            },
            side: OffsetSide::Right,
            distance_mm: RationalMeasure {
                numerator: 1,
                denominator: 4,
            },
            max_deviation_mm: APPROX,
            max_depth: 16,
            interval: [measure(0), measure(1)],
        };
        for (result, shared_weights) in [
            (compact_planar_bezier(&request, 12).unwrap(), false),
            (compact_parent_contact(&request, 12).unwrap(), true),
        ] {
            let net: Vec<_> = result
                .controls
                .iter()
                .map(|h| h.map(|v| Q::from_integer(v.into())))
                .collect();
            for j in 0..=32 {
                let at = Q::new(j.into(), 32.into());
                let h = crate::exact::bezier::evaluate(&net, &at);
                let xy: [f64; 2] = std::array::from_fn(|i| (&h[i] / &h[3]).to_f64().unwrap());
                let t = at.to_f64().unwrap();
                let w = 1.0 + 2.0 * t - 2.0 * t * t;
                if shared_weights {
                    assert_eq!(
                        &h[3] / &net[0][3],
                        Q::one() + &at + &at - &at * &at - &at * &at
                    );
                }
                let (x, y) = (4.0 * t + t * t, 8.0 * t - 7.0 * t * t);
                let (tx, ty) = (
                    (4.0 + 2.0 * t) * w - x * (2.0 - 4.0 * t),
                    (8.0 - 14.0 * t) * w - y * (2.0 - 4.0 * t),
                );
                let len = tx.hypot(ty);
                let error =
                    (xy[0] - x / w - 0.25 * ty / len).hypot(xy[1] - y / w + 0.25 * tx / len);
                assert!(error < crate::tolerance::approx_mm());
            }
        }
    }
}
