use super::*;

#[derive(Clone)]
struct MovingControl {
    before: Point,
    after: Point,
    weight: Q,
}

#[derive(Clone)]
struct CellMotion {
    controls: Vec<MovingControl>,
    degree_u: usize,
}

mod adjacency;
pub(super) use adjacency::assert_section_partition_disjoint;

fn section_motions(before: &Section, after: &Section) -> Vec<CellMotion> {
    assert_eq!(before.len(), after.len());
    let degree = if before.len() == 5 { 1 } else { 2 };
    let spans = (before.len() - 1) / degree;
    (0..spans)
        .map(|span| {
            let mut controls = Vec::new();
            for row in span * degree..=span * degree + degree {
                for rail in 0..2 {
                    assert_eq!(before[row][rail].weight, after[row][rail].weight);
                    controls.push(MovingControl {
                        before: before[row][rail].point.clone(),
                        after: after[row][rail].point.clone(),
                        weight: before[row][rail].weight.clone(),
                    });
                }
            }
            CellMotion {
                controls,
                degree_u: degree,
            }
        })
        .collect()
}

fn motion_at(motion: &CellMotion, t: &Q) -> Vec<Point> {
    motion
        .controls
        .iter()
        .map(|control| lerp_point(&control.before, &control.after, t))
        .collect()
}

fn split_weighted_curve(controls: &[MovingControl]) -> (Vec<MovingControl>, Vec<MovingControl>) {
    let combine = |a: &MovingControl, b: &MovingControl| {
        let weight = (&a.weight + &b.weight) / q(2, 1);
        let point = |p: &Point, qv: &Point| {
            std::array::from_fn(|axis| {
                (&p[axis] * &a.weight + &qv[axis] * &b.weight) / (&a.weight + &b.weight)
            })
        };
        MovingControl {
            before: point(&a.before, &b.before),
            after: point(&a.after, &b.after),
            weight,
        }
    };
    let mut level = controls.to_vec();
    let mut left = vec![level[0].clone()];
    let mut right = vec![level[level.len() - 1].clone()];
    while level.len() > 1 {
        level = level
            .windows(2)
            .map(|pair| combine(&pair[0], &pair[1]))
            .collect();
        left.push(level[0].clone());
        right.push(level[level.len() - 1].clone());
    }
    right.reverse();
    (left, right)
}

fn split_cell(motion: &CellMotion, axis: usize) -> [CellMotion; 2] {
    if axis == 0 {
        let rows = motion.degree_u + 1;
        let mut left = Vec::new();
        let mut right = Vec::new();
        for rail in 0..2 {
            let curve: Vec<_> = (0..rows)
                .map(|row| motion.controls[row * 2 + rail].clone())
                .collect();
            let (l, r) = split_weighted_curve(&curve);
            if rail == 0 {
                left.resize(rows * 2, motion.controls[0].clone());
                right.resize(rows * 2, motion.controls[0].clone());
            }
            for row in 0..rows {
                left[row * 2 + rail] = l[row].clone();
                right[row * 2 + rail] = r[row].clone();
            }
        }
        [
            CellMotion {
                controls: left,
                degree_u: motion.degree_u,
            },
            CellMotion {
                controls: right,
                degree_u: motion.degree_u,
            },
        ]
    } else {
        let mut left = Vec::new();
        let mut right = Vec::new();
        for row in 0..=motion.degree_u {
            let (l, r) = split_weighted_curve(&motion.controls[row * 2..row * 2 + 2]);
            left.extend(l);
            right.extend(r);
        }
        [
            CellMotion {
                controls: left,
                degree_u: motion.degree_u,
            },
            CellMotion {
                controls: right,
                degree_u: motion.degree_u,
            },
        ]
    }
}

fn rectangular_cell(x0: &Q, x1: &Q, y0: &Q, y1: &Q) -> CellMotion {
    let points = [
        point(x0.clone(), y0.clone()),
        point(x0.clone(), y1.clone()),
        point(x1.clone(), y0.clone()),
        point(x1.clone(), y1.clone()),
    ];
    CellMotion {
        controls: points
            .into_iter()
            .map(|point| MovingControl {
                before: point.clone(),
                after: point,
                weight: Q::one(),
            })
            .collect(),
        degree_u: 1,
    }
}

fn separates_for_blend(fixed: &CellMotion, moving: &CellMotion) -> bool {
    for axis in 0..2 {
        let fixed_min = fixed
            .controls
            .iter()
            .map(|control| {
                control.before[axis]
                    .clone()
                    .min(control.after[axis].clone())
            })
            .min()
            .unwrap();
        let fixed_max = fixed
            .controls
            .iter()
            .map(|control| {
                control.before[axis]
                    .clone()
                    .max(control.after[axis].clone())
            })
            .max()
            .unwrap();
        let moving_min = moving
            .controls
            .iter()
            .map(|control| {
                control.before[axis]
                    .clone()
                    .min(control.after[axis].clone())
            })
            .min()
            .unwrap();
        let moving_max = moving
            .controls
            .iter()
            .map(|control| {
                control.before[axis]
                    .clone()
                    .max(control.after[axis].clone())
            })
            .max()
            .unwrap();
        if fixed_max < moving_min || moving_max < fixed_min {
            return true;
        }
    }
    let parameters = [Q::zero(), q(1, 2), Q::one()];
    let orientation = |a: usize, b: usize, p: usize, use_fixed: bool| {
        quadratic_bernstein(std::array::from_fn(|sample| {
            let t = &parameters[sample];
            let fixed = motion_at(fixed, t);
            let moving = motion_at(moving, t);
            if use_fixed {
                cross(&fixed[a], &fixed[b], &fixed[p])
            } else {
                cross(&fixed[a], &fixed[b], &moving[p])
            }
        }))
    };
    (0..fixed.controls.len()).any(|a| {
        (a + 1..fixed.controls.len()).any(|b| {
            let support: Vec<_> = (0..fixed.controls.len())
                .map(|p| orientation(a, b, p, true))
                .collect();
            let other: Vec<_> = (0..moving.controls.len())
                .map(|p| orientation(a, b, p, false))
                .collect();
            let support_positive = support
                .iter()
                .all(|poly| poly.iter().all(|v| v >= &Q::zero()))
                && support.iter().flatten().any(|v| v > &Q::zero());
            let support_negative = support
                .iter()
                .all(|poly| poly.iter().all(|v| v <= &Q::zero()))
                && support.iter().flatten().any(|v| v < &Q::zero());
            let other_positive = other.iter().all(|poly| poly.iter().all(|v| v > &Q::zero()));
            let other_negative = other.iter().all(|poly| poly.iter().all(|v| v < &Q::zero()));
            (support_positive && other_negative) || (support_negative && other_positive)
        })
    })
}

fn vertex_contact_separation(first: &CellMotion, second: &CellMotion) -> Option<(Point, Point)> {
    let parameters = [Q::zero(), q(1, 2), Q::one()];
    for shared_first in 0..first.controls.len() {
        for shared_second in 0..second.controls.len() {
            if first.controls[shared_first].before == second.controls[shared_second].before
                && first.controls[shared_first].after == second.controls[shared_second].after
            {
                let shared_motion = &first.controls[shared_first];
                for a in 0..first.controls.len() {
                    for b in 0..second.controls.len() {
                        if a == shared_first || b == shared_second {
                            continue;
                        }
                        for subtract in [false, true] {
                            let orientation = |use_first: bool, point_index: usize| {
                                quadratic_bernstein(std::array::from_fn(|sample| {
                                    let t = &parameters[sample];
                                    let first_points = motion_at(first, t);
                                    let second_points = motion_at(second, t);
                                    let p =
                                        lerp_point(&shared_motion.before, &shared_motion.after, t);
                                    let av =
                                        [&first_points[a][0] - &p[0], &first_points[a][1] - &p[1]];
                                    let bv = [
                                        &second_points[b][0] - &p[0],
                                        &second_points[b][1] - &p[1],
                                    ];
                                    let direction: [Q; 2] = std::array::from_fn(|axis| {
                                        if subtract {
                                            &av[axis] - &bv[axis]
                                        } else {
                                            &av[axis] + &bv[axis]
                                        }
                                    });
                                    let point = if use_first {
                                        &first_points[point_index]
                                    } else {
                                        &second_points[point_index]
                                    };
                                    let relative = [&point[0] - &p[0], &point[1] - &p[1]];
                                    direction[0].clone() * relative[1].clone()
                                        - direction[1].clone() * relative[0].clone()
                                }))
                            };
                            let first_signs: Vec<_> = (0..first.controls.len())
                                .map(|index| orientation(true, index))
                                .collect();
                            let second_signs: Vec<_> = (0..second.controls.len())
                                .map(|index| orientation(false, index))
                                .collect();
                            let strict_sign =
                                |values: &[[Q; 3]], controls: &CellMotion, positive: bool| {
                                    values.iter().enumerate().all(|(index, poly)| {
                                        if poly.iter().all(Zero::is_zero) {
                                            controls.controls[index].before == shared_motion.before
                                                && controls.controls[index].after
                                                    == shared_motion.after
                                        } else if positive {
                                            poly.iter().all(|v| v > &Q::zero())
                                        } else {
                                            poly.iter().all(|v| v < &Q::zero())
                                        }
                                    })
                                };
                            if (strict_sign(&first_signs, first, true)
                                && strict_sign(&second_signs, second, false))
                                || (strict_sign(&first_signs, first, false)
                                    && strict_sign(&second_signs, second, true))
                            {
                                return Some((
                                    shared_motion.before.clone(),
                                    shared_motion.after.clone(),
                                ));
                            }
                        }
                    }
                }
            } else {
                continue;
            }
        }
    }
    None
}

fn has_vertex_contact_separation(first: &CellMotion, second: &CellMotion) -> bool {
    vertex_contact_separation(first, second).is_some()
}

fn separated_with_subdivision(
    first: &CellMotion,
    second: &CellMotion,
    depth: usize,
    budget: usize,
) -> bool {
    if separates_for_blend(first, second) || has_vertex_contact_separation(first, second) {
        return true;
    }
    if depth >= budget {
        return false;
    }
    let axis = (depth / 2) % 2;
    if depth % 2 == 0 {
        split_cell(first, axis)
            .iter()
            .all(|child| separated_with_subdivision(child, second, depth + 1, budget))
    } else {
        split_cell(second, axis)
            .iter()
            .all(|child| separated_with_subdivision(first, child, depth + 1, budget))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_motion() -> CellMotion {
        let before = [
            point(q(0, 1), q(0, 1)),
            point(q(0, 1), q(1, 1)),
            point(q(2, 1), q(0, 1)),
            point(q(2, 1), q(1, 1)),
        ];
        let after = [
            point(q(1, 5), q(1, 4)),
            point(q(1, 4), q(5, 4)),
            point(q(9, 5), q(1, 5)),
            point(q(2, 1), q(6, 5)),
        ];
        let weights = [q(1, 1), q(2, 1), q(3, 1), q(4, 1)];
        CellMotion {
            controls: (0..4)
                .map(|index| MovingControl {
                    before: before[index].clone(),
                    after: after[index].clone(),
                    weight: weights[index].clone(),
                })
                .collect(),
            degree_u: 1,
        }
    }

    fn homogeneous_at(motion: &CellMotion, u: &Q, v: &Q, blend: &Q) -> [Q; 3] {
        let bu = [Q::one() - u, u.clone()];
        let bv = [Q::one() - v, v.clone()];
        let mut result = [Q::zero(), Q::zero(), Q::zero()];
        for i in 0..2 {
            for j in 0..2 {
                let control = &motion.controls[i * 2 + j];
                let weight = &control.weight * &bu[i] * &bv[j];
                for axis in 0..2 {
                    let coordinate =
                        &control.before[axis] * (Q::one() - blend) + &control.after[axis] * blend;
                    result[axis] += coordinate * &weight;
                }
                result[2] += weight;
            }
        }
        result
    }

    fn inside_control_hull(point: &Point, motion: &CellMotion, blend: &Q) -> bool {
        let corner_indices = [0, 1, 3, 2];
        let corners: Vec<Point> = corner_indices
            .iter()
            .map(|&index| {
                let control = &motion.controls[index];
                std::array::from_fn(|axis| {
                    &control.before[axis] * (Q::one() - blend) + &control.after[axis] * blend
                })
            })
            .collect();
        let orientation = cross(&corners[0], &corners[1], &corners[2]);
        assert_ne!(orientation, Q::zero());
        corners.iter().enumerate().all(|(index, _)| {
            let sign = cross(&corners[index], &corners[(index + 1) % 4], point);
            if orientation > Q::zero() {
                sign >= Q::zero()
            } else {
                sign <= Q::zero()
            }
        })
    }

    fn assert_child_hulls_within_parent(parent: &CellMotion, children: &[CellMotion; 2]) {
        for blend in [Q::zero(), Q::one()] {
            for child in children {
                for control in &child.controls {
                    let point = std::array::from_fn(|axis| {
                        &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
                    });
                    assert!(inside_control_hull(&point, parent, &blend));
                }
            }
        }
    }

    #[test]
    fn rational_cell_split_is_exact_and_children_stay_in_parent_hull() {
        let parent = test_motion();
        let samples = [Q::zero(), q(1, 2), Q::one()];
        for axis in 0..2 {
            let children = split_cell(&parent, axis);
            assert_child_hulls_within_parent(&parent, &children);
            for blend in [Q::zero(), Q::one()] {
                for first in &samples {
                    for second in &samples {
                        let (child_parameter, untouched) = if axis == 0 {
                            (first, second)
                        } else {
                            (second, first)
                        };
                        let left_parent = child_parameter / q(2, 1);
                        let right_parent = (Q::one() + child_parameter) / q(2, 1);
                        let (left_u, left_v) = if axis == 0 {
                            (&left_parent, untouched)
                        } else {
                            (untouched, &left_parent)
                        };
                        let (right_u, right_v) = if axis == 0 {
                            (&right_parent, untouched)
                        } else {
                            (untouched, &right_parent)
                        };
                        let (left_child_u, left_child_v) = if axis == 0 {
                            (child_parameter, untouched)
                        } else {
                            (untouched, child_parameter)
                        };
                        let (right_child_u, right_child_v) = if axis == 0 {
                            (child_parameter, untouched)
                        } else {
                            (untouched, child_parameter)
                        };
                        assert_eq!(
                            homogeneous_at(&children[0], left_child_u, left_child_v, &blend),
                            homogeneous_at(&parent, left_u, left_v, &blend),
                        );
                        assert_eq!(
                            homogeneous_at(&children[1], right_child_u, right_child_v, &blend),
                            homogeneous_at(&parent, right_u, right_v, &blend),
                        );
                    }
                }
            }
        }
    }
}
