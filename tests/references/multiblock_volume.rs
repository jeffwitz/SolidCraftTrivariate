//! Independent integration of the stored homogeneous control nets.
//!
//! This oracle does not call the production map evaluator, treatment planner,
//! volume report or certificate. Gauss integration checks the geometric result;
//! sampled Jacobians are diagnostics and never substitute for certification.

use solidcraft_trivariate::json::Json;

#[derive(Clone)]
struct AxisPoint {
    weight: f64,
    basis: Vec<f64>,
    derivative: Vec<f64>,
}

fn gauss(order: usize) -> Vec<(f64, f64)> {
    (0..order)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
            let mut derivative = 0.0;
            for _ in 0..64 {
                let (mut previous, mut value) = (1.0, x);
                for degree in 2..=order {
                    let next = ((2 * degree - 1) as f64 * x * value
                        - (degree - 1) as f64 * previous)
                        / degree as f64;
                    previous = value;
                    value = next;
                }
                derivative = order as f64 * (x * value - previous) / (x * x - 1.0);
                let step = value / derivative;
                x -= step;
                if step.abs() < 2e-16 {
                    break;
                }
            }
            (
                (x + 1.0) / 2.0,
                1.0 / ((1.0 - x * x) * derivative * derivative),
            )
        })
        .collect()
}

fn bernstein(degree: usize, index: usize, t: f64) -> f64 {
    let binomial = (0..index).fold(1.0, |value, k| value * (degree - k) as f64 / (k + 1) as f64);
    binomial * t.powi(index as i32) * (1.0 - t).powi((degree - index) as i32)
}

fn axis_rule(degree: usize, order: usize) -> Vec<AxisPoint> {
    gauss(order)
        .into_iter()
        .map(|(t, weight)| AxisPoint {
            weight,
            basis: (0..=degree).map(|i| bernstein(degree, i, t)).collect(),
            derivative: (0..=degree)
                .map(|i| {
                    degree as f64
                        * (if i == 0 {
                            0.0
                        } else {
                            bernstein(degree - 1, i - 1, t)
                        } - if i == degree {
                            0.0
                        } else {
                            bernstein(degree - 1, i, t)
                        })
                })
                .collect(),
        })
        .collect()
}

/// A degree-one homogeneous coordinate can concentrate the whole Jacobian
/// between a boundary and the nearest Gauss point. Multiplying its high plane
/// by a positive constant `k` composes the map with the bijection
/// `t -> k*t/(1-t+k*t)`. The integral over the image is unchanged.
fn balance_linear_axes(controls: &mut [[f64; 4]], degree: &[usize]) {
    for axis in 0..3 {
        if degree[axis] != 1 {
            continue;
        }
        let stride: usize = degree[axis + 1..].iter().map(|d| d + 1).product();
        let mut least = f64::INFINITY;
        let mut greatest: f64 = 0.0;
        for row in controls.chunks_exact(2 * stride) {
            for i in 0..stride {
                let ratio = row[i][3] / row[stride + i][3];
                assert!(ratio.is_finite() && ratio > 0.0);
                least = least.min(ratio);
                greatest = greatest.max(ratio);
            }
        }
        // Minimize the largest absolute log weight ratio over these pairs.
        let k = (least * greatest).sqrt();
        if k != 1.0 {
            for row in controls.chunks_exact_mut(2 * stride) {
                for point in &mut row[stride..] {
                    for h in point {
                        *h *= k;
                    }
                }
            }
        }
    }
}

/// Return total signed volume and the minimum interior sampled determinant.
pub fn integrate(model: &Json, rational_order: usize) -> (f64, f64) {
    let mut total = 0.0;
    let mut minimum = f64::INFINITY;
    for block in model.field("blocks").unwrap().items().unwrap() {
        let degree: Vec<usize> = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|n| n.number().unwrap())
            .collect();
        let mut controls: Vec<[f64; 4]> = block
            .field("controls")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|row| {
                row.items()
                    .unwrap()
                    .iter()
                    .map(|n| n.number::<i128>().unwrap() as f64)
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap()
            })
            .collect();
        let at = |i: usize, j: usize, k: usize| (i * (degree[1] + 1) + j) * (degree[2] + 1) + k;
        let mut rational_axis = [false; 3];
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                for k in 0..=degree[2] {
                    let point = [i, j, k];
                    for axis in 0..3 {
                        let mut base = point;
                        base[axis] = 0;
                        rational_axis[axis] |=
                            controls[at(i, j, k)][3] != controls[at(base[0], base[1], base[2])][3];
                    }
                }
            }
        }
        // Translation and one homogeneous gauge improve numerical conditioning
        // without changing derivatives. This is separate from kernel arithmetic.
        let origin = controls[0];
        let gauge = controls.iter().map(|c| c[3]).fold(0.0, f64::max);
        for control in &mut controls {
            for axis in 0..3 {
                control[axis] = (control[axis] - control[3] * origin[axis] / origin[3]) / gauge;
            }
            control[3] /= gauge;
        }
        balance_linear_axes(&mut controls, &degree);
        let rules: Vec<_> = (0..3)
            .map(|axis| {
                // With a denominator independent of this axis the determinant
                // has polynomial degree at most 3*p-1 in that coordinate.
                let order = if rational_axis[axis] {
                    rational_order
                } else {
                    (3 * degree[axis]).div_ceil(2).max(2)
                };
                axis_rule(degree[axis], order)
            })
            .collect();
        for u in &rules[0] {
            for v in &rules[1] {
                for w in &rules[2] {
                    let mut h = [0.0; 4];
                    let mut derivatives = [[0.0; 4]; 3];
                    for i in 0..=degree[0] {
                        for j in 0..=degree[1] {
                            for k in 0..=degree[2] {
                                let coefficient = [
                                    u.basis[i] * v.basis[j] * w.basis[k],
                                    u.derivative[i] * v.basis[j] * w.basis[k],
                                    u.basis[i] * v.derivative[j] * w.basis[k],
                                    u.basis[i] * v.basis[j] * w.derivative[k],
                                ];
                                for (axis, value) in controls[at(i, j, k)].iter().enumerate() {
                                    h[axis] += coefficient[0] * value;
                                    for direction in 0..3 {
                                        derivatives[direction][axis] +=
                                            coefficient[direction + 1] * value;
                                    }
                                }
                            }
                        }
                    }
                    let jacobian: [[f64; 3]; 3] = std::array::from_fn(|axis| {
                        std::array::from_fn(|direction| {
                            (derivatives[direction][axis] * h[3]
                                - h[axis] * derivatives[direction][3])
                                / h[3].powi(2)
                        })
                    });
                    let [a, b, c] = jacobian;
                    let determinant = a[0] * (b[1] * c[2] - b[2] * c[1])
                        - a[1] * (b[0] * c[2] - b[2] * c[0])
                        + a[2] * (b[0] * c[1] - b[1] * c[0]);
                    assert!(determinant.is_finite(), "nonfinite stored-map determinant");
                    minimum = minimum.min(determinant);
                    total += u.weight * v.weight * w.weight * determinant;
                }
            }
        }
    }
    (total, minimum)
}
