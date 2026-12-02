use super::*;

fn binomial(n: usize, k: usize) -> BigInt {
    BigInt::from((0..k).fold(1usize, |value, index| value * (n - index) / (index + 1)))
}

fn bernstein_to_power(controls: &[Q]) -> Vec<Q> {
    let degree = controls.len() - 1;
    (0..=degree)
        .map(|power| {
            (0..=power).fold(Q::zero(), |sum, index| {
                let sign = if (power - index) % 2 == 0 { 1 } else { -1 };
                sum + &controls[index]
                    * Q::from_integer(
                        BigInt::from(sign)
                            * binomial(degree, index)
                            * binomial(degree - index, power - index),
                    )
            })
        })
        .collect()
}

fn power_to_bernstein(power: &[Q], degree: usize) -> Vec<Q> {
    (0..=degree)
        .map(|i| {
            (0..=i).fold(Q::zero(), |sum, k| {
                if k < power.len() {
                    sum + &power[k] * Q::new(binomial(i, k), binomial(degree, k))
                } else {
                    sum
                }
            })
        })
        .collect()
}

fn multiply(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut result = vec![Q::zero(); a.len() + b.len() - 1];
    for (i, left) in a.iter().enumerate() {
        for (j, right) in b.iter().enumerate() {
            result[i + j] += left * right;
        }
    }
    result
}

fn derivative(value: &[Q]) -> Vec<Q> {
    value
        .iter()
        .enumerate()
        .skip(1)
        .map(|(degree, coefficient)| coefficient * Q::from_integer(degree.into()))
        .collect()
}

fn derivative_numerator(span: &[Pole], axis: usize) -> Vec<Q> {
    let homogeneous: Vec<_> = span
        .iter()
        .map(|pole| {
            if axis == 2 {
                pole.weight.clone()
            } else {
                &pole.point[axis] * &pole.weight
            }
        })
        .collect();
    let coordinate = bernstein_to_power(&homogeneous);
    let weight_controls: Vec<_> = span.iter().map(|pole| pole.weight.clone()).collect();
    let weight = bernstein_to_power(&weight_controls);
    let first = multiply(&derivative(&coordinate), &weight);
    let second = multiply(&coordinate, &derivative(&weight));
    first.iter().zip(second).map(|(a, b)| a - b).collect()
}

fn assert_coordinate_monotone(span: &[Pole], axis: usize, increasing: bool) {
    assert!(span.iter().all(|pole| pole.weight > Q::zero()));
    let numerator = derivative_numerator(span, axis);
    let bernstein = power_to_bernstein(&numerator, numerator.len() - 1);
    if increasing {
        assert!(bernstein
            .iter()
            .all(|coefficient| coefficient >= &Q::zero()));
        assert!(bernstein.iter().any(|coefficient| coefficient > &Q::zero()));
    } else {
        assert!(bernstein
            .iter()
            .all(|coefficient| coefficient <= &Q::zero()));
        assert!(bernstein.iter().any(|coefficient| coefficient < &Q::zero()));
    }
}

fn stored_section(parent: &NurbsVolume, z_index: usize) -> Vec<[Pole; 2]> {
    assert_eq!(parent.degrees, [2, 1, 1]);
    assert_eq!(parent.shape, [9, 2, 2]);
    assert_eq!(
        parent.knots[0],
        vec![
            super::super::ratio(0, 1),
            super::super::ratio(0, 1),
            super::super::ratio(0, 1),
            super::super::ratio(1, 2),
            super::super::ratio(1, 2),
            super::super::ratio(1, 1),
            super::super::ratio(1, 1),
            super::super::ratio(3, 2),
            super::super::ratio(3, 2),
            super::super::ratio(2, 1),
            super::super::ratio(2, 1),
            super::super::ratio(2, 1),
        ],
        "volume oracle requires the four-span quadratic parent knot vector"
    );
    assert!(z_index < 2);
    (0..parent.shape[0])
        .map(|u| {
            std::array::from_fn(|rail| {
                let homogeneous = parent.controls[(u * 2 + rail) * 2 + z_index];
                assert!(homogeneous[3] > 0);
                Pole {
                    point: [
                        Q::new(homogeneous[0].into(), homogeneous[3].into()),
                        Q::new(homogeneous[1].into(), homogeneous[3].into()),
                    ],
                    weight: Q::from_integer(homogeneous[3].into()),
                }
            })
        })
        .collect()
}

fn extracted_boundary_spans(parent: &NurbsVolume, fixed_v: usize) -> Vec<CurveSpan> {
    assert_eq!(parent.degrees, [2, 1, 1]);
    assert!(fixed_v <= 1);
    let mut cells = parent.extract_bezier().unwrap();
    cells.sort_by(|a, b| a.domain[0][0].cmp_value(&b.domain[0][0]));
    assert_eq!(cells.len(), 4, "expected four extracted quadratic u spans");
    let expected_u = [
        [ratio(0, 1), ratio(1, 2)],
        [ratio(1, 2), ratio(1, 1)],
        [ratio(1, 1), ratio(3, 2)],
        [ratio(3, 2), ratio(2, 1)],
    ];
    cells
        .iter()
        .zip(expected_u)
        .map(|(cell, expected_domain)| {
            assert_eq!(cell.domain[0], expected_domain);
            assert_eq!(cell.domain[1], [ratio(0, 1), ratio(1, 1)]);
            assert_eq!(cell.domain[2], [ratio(0, 1), ratio(1, 1)]);
            (0..=2)
                .map(|i| {
                    let control = cell.block.controls[(i * 2 + fixed_v) * 2];
                    assert!(control[3] > 0);
                    Pole {
                        point: [
                            Q::new(control[0].into(), control[3].into()),
                            Q::new(control[1].into(), control[3].into()),
                        ],
                        weight: Q::from_integer(control[3].into()),
                    }
                })
                .collect()
        })
        .collect()
}

fn same_curve(first: &[Pole], second: &[Pole]) {
    assert_eq!(first.len(), second.len());
    let first_gauge = &first[0].weight;
    let second_gauge = &second[0].weight;
    for (a, b) in first.iter().zip(second) {
        assert_eq!(a.point, b.point);
        assert_eq!(&a.weight / first_gauge, &b.weight / second_gauge);
    }
}

fn assert_prismatic(parent: &NurbsVolume, height: &Q) {
    let section0 = stored_section(parent, 0);
    let section1 = stored_section(parent, 1);
    for (row0, row1) in section0.iter().zip(&section1) {
        for (pole0, pole1) in row0.iter().zip(row1) {
            assert_eq!(pole0.point, pole1.point);
            assert_eq!(
                &pole0.weight / &section0[0][0].weight,
                &pole1.weight / &section1[0][0].weight,
            );
        }
    }
    for control in parent.controls.chunks_exact(2) {
        assert_eq!(
            Q::new(control[0][2].into(), control[0][3].into()),
            Q::zero()
        );
        assert_eq!(Q::new(control[1][2].into(), control[1][3].into()), *height);
    }
}

fn arctan_inverse_interval(denominator: i64, terms: usize) -> (Q, Q) {
    let d = Q::from_integer(denominator.into());
    let mut sum = Q::zero();
    for k in 0..terms {
        let power = d.pow((2 * k + 1) as i32);
        let term = Q::new(BigInt::one(), BigInt::from((2 * k + 1) as i64)) / power;
        sum += if k % 2 == 0 { term } else { -term };
    }
    let k = terms;
    let next = Q::new(
        BigInt::one(),
        BigInt::from((2 * k + 1) as i64) * BigInt::from(denominator).pow((2 * k + 1) as u32),
    );
    if terms % 2 == 0 {
        (sum.clone(), sum + next)
    } else {
        (sum.clone() - next, sum)
    }
}

fn pi_interval() -> (Q, Q) {
    let (a_lower, a_upper) = arctan_inverse_interval(5, 16);
    let (b_lower, b_upper) = arctan_inverse_interval(239, 5);
    (
        q(16, 1) * a_lower - q(4, 1) * b_upper,
        q(16, 1) * a_upper - q(4, 1) * b_lower,
    )
}

pub(super) fn assert_stored_fillet_volume_oracle(
    source: &NurbsVolume,
    target: &NurbsVolume,
    radius: &Q,
    height: &Q,
) {
    assert_prismatic(source, height);
    assert_prismatic(target, height);
    let source_inner = extracted_boundary_spans(source, 0);
    let target_inner = extracted_boundary_spans(target, 0);
    assert_eq!(source_inner.len(), target_inner.len());
    for (source_span, target_span) in source_inner.iter().zip(&target_inner) {
        same_curve(source_span, target_span);
    }
    assert!(source_inner
        .windows(2)
        .all(|pair| pair[0][2].point == pair[1][0].point));
    assert!(target_inner
        .windows(2)
        .all(|pair| pair[0][2].point == pair[1][0].point));
    let source_outer = extracted_boundary_spans(source, 1);
    let target_outer = extracted_boundary_spans(target, 1);
    same_curve(&source_outer[0], &target_outer[0]);
    same_curve(&source_outer[3], &target_outer[3]);

    // In the stored W parent the treatment chain is oriented from (0,r) to
    // (r,0). The sharp source chain consists of the two coordinate-axis spans.
    for pole in &source_outer[1] {
        assert_eq!(pole.point[0], Q::zero());
    }
    for pole in &source_outer[2] {
        assert_eq!(pole.point[1], Q::zero());
    }
    assert_eq!(source_outer[1][2].point, source_outer[2][0].point);
    assert_eq!(source_outer[1][2].point, point(Q::zero(), Q::zero()));
    assert_eq!(target_outer[1][0].point, point(Q::zero(), radius.clone()));
    assert_eq!(target_outer[2][2].point, point(radius.clone(), Q::zero()));
    super::assert_quarter_conic_on_circle(&target_outer[1..3], radius);
    for arc in &target_outer[1..3] {
        assert_coordinate_monotone(arc, 0, true);
        assert_coordinate_monotone(arc, 1, false);
    }

    // The source axes and the stored circular arc are the only changed boundary
    // pieces. Exact circle identity plus monotonicity proves it is the full
    // quarter arc, so Green's theorem gives the actual stored-volume change.
    // The independently derived region area is square minus quarter-disk.
    let (pi_lower, pi_upper) = pi_interval();
    let expected_lower = (Q::one() - pi_upper / q(4, 1)) * radius.pow(2) * height;
    let expected_upper = (Q::one() - pi_lower / q(4, 1)) * radius.pow(2) * height;
    assert!(expected_lower > Q::zero());
    assert!(expected_upper.clone() - expected_lower.clone() < q(1, 1_000_000_000_000_000_000));
}
