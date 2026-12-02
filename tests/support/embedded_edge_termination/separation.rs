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

fn has_vertex_contact_separation(first: &CellMotion, second: &CellMotion) -> bool {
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
                                return true;
                            }
                        }
                    }
                }
            } else {
                continue;
            }
        }
    }
    false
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

pub(super) fn assert_section_partition_disjoint(
    w_source: &Section,
    w_target: &Section,
    f_source: &Section,
    f_target: &Section,
    a: &Q,
    c: &Q,
) {
    let mut cells = section_motions(w_source, w_target);
    let w_count = cells.len();
    cells.extend(section_motions(f_source, f_target));
    let f_start = w_count;
    let r_start = cells.len();
    let middle = (a + c) / q(2, 1);
    let coords = [c.clone(), middle, a.clone()];
    for x_segment in 0..2 {
        for y_segment in 0..2 {
            let x0 = &coords[2 - x_segment];
            let x1 = &coords[1 - x_segment];
            let y0 = &coords[2 - y_segment];
            let y1 = &coords[1 - y_segment];
            cells.push(CellMotion {
                controls: vec![
                    point(x0.clone(), y0.clone()),
                    point(x1.clone(), y0.clone()),
                    point(x1.clone(), y1.clone()),
                    point(x0.clone(), y1.clone()),
                ]
                .into_iter()
                .map(|point| MovingControl {
                    before: point.clone(),
                    after: point,
                    weight: Q::one(),
                })
                .collect(),
                degree_u: 1,
            });
        }
    }
    let mut adjacent = BTreeSet::new();
    let mut mark = |a: usize, b: usize| {
        adjacent.insert((a.min(b), a.max(b)));
    };
    for start in [0, f_start] {
        for index in start..start + 3 {
            mark(index, index + 1);
        }
    }
    for w in 0..w_count {
        mark(w, f_start + (w_count - 1 - w));
    }
    mark(f_start, r_start + 1);
    mark(f_start + 1, r_start + 3);
    mark(f_start + 2, r_start + 3);
    mark(f_start + 3, r_start + 2);
    for x0 in 0..2 {
        for y0 in 0..2 {
            let first = r_start + x0 * 2 + y0;
            for x1 in 0..2 {
                for y1 in 0..2 {
                    if x0 + y0 < x1 + y1 && x0.abs_diff(x1) + y0.abs_diff(y1) == 1 {
                        mark(first, r_start + x1 * 2 + y1);
                    }
                }
            }
        }
    }
    for first in 0..cells.len() {
        for second in first + 1..cells.len() {
            if adjacent.contains(&(first, second)) {
                continue;
            }
            let separate = separated_with_subdivision(&cells[first], &cells[second], 0, 10)
                || separated_with_subdivision(&cells[second], &cells[first], 0, 10);
            assert!(
                separate,
                "section cells {first} and {second} are not proved disjoint across W/F/R"
            );
        }
    }
}
