use super::*;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum CellSide {
    U0,
    U1,
    V0,
    V1,
}

fn binomial(n: usize, k: usize) -> i64 {
    let k = k.min(n - k);
    (0..k).fold(1_i64, |value, index| {
        value * (n - index) as i64 / (index + 1) as i64
    })
}

fn basis(degree: usize, t: &Q) -> Vec<Q> {
    (0..=degree)
        .map(|index| {
            q(binomial(degree, index), 1)
                * t.pow(index as i32)
                * (Q::one() - t).pow((degree - index) as i32)
        })
        .collect()
}

fn homogeneous(control: &MovingControl, blend: &Q) -> [Q; 3] {
    let point: [Q; 2] = std::array::from_fn(|axis| {
        &control.before[axis] * (Q::one() - blend) + &control.after[axis] * blend
    });
    [
        &point[0] * &control.weight,
        &point[1] * &control.weight,
        control.weight.clone(),
    ]
}

fn weighted_sum(controls: &[[Q; 3]], coefficients: &[Q]) -> [Q; 3] {
    std::array::from_fn(|axis| {
        controls
            .iter()
            .zip(coefficients)
            .fold(Q::zero(), |sum, (control, coefficient)| {
                sum + &control[axis] * coefficient
            })
    })
}

fn boundary_and_inward<'a>(
    motion: &'a CellMotion,
    side: CellSide,
) -> (Vec<&'a MovingControl>, Vec<&'a MovingControl>) {
    let p = motion.degree_u;
    match side {
        CellSide::U0 => (
            (0..2).map(|v| &motion.controls[v]).collect(),
            (0..2).map(|v| &motion.controls[2 + v]).collect(),
        ),
        CellSide::U1 => (
            (0..2).map(|v| &motion.controls[p * 2 + v]).collect(),
            (0..2).map(|v| &motion.controls[(p - 1) * 2 + v]).collect(),
        ),
        CellSide::V0 => (
            (0..=p).map(|u| &motion.controls[u * 2]).collect(),
            (0..=p).map(|u| &motion.controls[u * 2 + 1]).collect(),
        ),
        CellSide::V1 => (
            (0..=p).map(|u| &motion.controls[u * 2 + 1]).collect(),
            (0..=p).map(|u| &motion.controls[u * 2]).collect(),
        ),
    }
}

fn edge_matches(
    first: &CellMotion,
    first_side: CellSide,
    second: &CellMotion,
    second_side: CellSide,
) -> Option<bool> {
    let (a, _) = boundary_and_inward(first, first_side);
    let (b, _) = boundary_and_inward(second, second_side);
    for reverse in [false, true] {
        if a.len() == b.len() {
            let b_reference = if reverse { b.last().unwrap() } else { b[0] };
            let valid = a.iter().enumerate().all(|(index, left)| {
                let right = b[if reverse { b.len() - 1 - index } else { index }];
                left.before == right.before
                    && left.after == right.after
                    && &left.weight * &b_reference.weight == &right.weight * &a[0].weight
            });
            if valid {
                return Some(reverse);
            }
        }
        if same_line_segment_trace(&a, &b, reverse) {
            return Some(reverse);
        }
    }
    None
}

fn monotone_segment(controls: &[&MovingControl]) -> bool {
    let before_delta = &controls.last().unwrap().before[0] - &controls[0].before[0];
    let after_delta = &controls.last().unwrap().after[0] - &controls[0].after[0];
    let axis = if (before_delta > Q::zero() && after_delta > Q::zero())
        || (before_delta < Q::zero() && after_delta < Q::zero())
    {
        0
    } else {
        1
    };
    let endpoint_delta_before = &controls.last().unwrap().before[axis] - &controls[0].before[axis];
    let endpoint_delta_after = &controls.last().unwrap().after[axis] - &controls[0].after[axis];
    if endpoint_delta_before.is_zero()
        || endpoint_delta_after.is_zero()
        || (endpoint_delta_before > Q::zero()) != (endpoint_delta_after > Q::zero())
    {
        return false;
    }
    let collinear = [Q::zero(), q(1, 2), Q::one()].into_iter().all(|blend| {
        let points: Vec<Point> = controls
            .iter()
            .map(|control| {
                std::array::from_fn(|axis| {
                    &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
                })
            })
            .collect();
        points
            .iter()
            .all(|point| cross(&points[0], points.last().unwrap(), point).is_zero())
    });
    let monotone_at_endpoints = [Q::zero(), Q::one()].into_iter().all(|blend| {
        let values: Vec<_> = controls
            .iter()
            .map(|control| {
                &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
            })
            .collect();
        let increasing = values.last().unwrap() > &values[0];
        values.windows(2).all(|pair| {
            if increasing {
                pair[1] >= pair[0]
            } else {
                pair[1] <= pair[0]
            }
        })
    });
    collinear && monotone_at_endpoints
}

fn same_line_segment_trace(
    first: &[&MovingControl],
    second: &[&MovingControl],
    reversed: bool,
) -> bool {
    let second: Vec<_> = if reversed {
        second.iter().rev().copied().collect()
    } else {
        second.to_vec()
    };
    let same_endpoints = [Q::zero(), Q::one()].into_iter().all(|blend| {
        let point = |control: &MovingControl| -> Point {
            std::array::from_fn(|axis| {
                &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
            })
        };
        point(first[0]) == point(second[0])
            && point(first.last().unwrap()) == point(second.last().unwrap())
    });
    let collinear = [Q::zero(), q(1, 2), Q::one()].into_iter().all(|blend| {
        [first, &second].into_iter().all(|controls| {
            let points: Vec<Point> = controls
                .iter()
                .map(|control| {
                    std::array::from_fn(|axis| {
                        &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
                    })
                })
                .collect();
            points
                .iter()
                .all(|point| cross(&points[0], points.last().unwrap(), point).is_zero())
        })
    });
    let monotone = monotone_segment(first) && monotone_segment(&second);
    same_endpoints && collinear && monotone
}

fn edge_side_determinant(motion: &CellMotion, side: CellSide, s: &Q, blend: &Q) -> Q {
    let (edge, inward) = boundary_and_inward(motion, side);
    let controls: Vec<_> = edge
        .iter()
        .map(|control| homogeneous(control, blend))
        .collect();
    let inward_controls: Vec<_> = inward
        .iter()
        .map(|control| homogeneous(control, blend))
        .collect();
    let b = basis(edge.len() - 1, s);
    let edge_h = weighted_sum(&controls, &b);
    let inward_h = weighted_sum(&inward_controls, &b);
    let derivative_controls: Vec<_> = controls
        .windows(2)
        .map(|pair| std::array::from_fn(|axis| &pair[1][axis] - &pair[0][axis]))
        .collect();
    let derivative_basis = basis(derivative_controls.len() - 1, s);
    let tangent_h = weighted_sum(&derivative_controls, &derivative_basis);
    let tangent_num: [Q; 2] =
        std::array::from_fn(|axis| &tangent_h[axis] * &edge_h[2] - &edge_h[axis] * &tangent_h[2]);
    let inward_num: [Q; 2] =
        std::array::from_fn(|axis| &inward_h[axis] * &edge_h[2] - &edge_h[axis] * &inward_h[2]);
    let determinant = tangent_num[0].clone() * inward_num[1].clone()
        - tangent_num[1].clone() * inward_num[0].clone();
    determinant
}

fn interpolation_matrix(degree: usize) -> Vec<Vec<Q>> {
    (0..=degree)
        .map(|sample| {
            let t = q(sample as i64, degree.max(1) as i64);
            basis(degree, &t)
        })
        .collect()
}

fn solve_exact(mut matrix: Vec<Vec<Q>>, mut values: Vec<Q>) -> Vec<Q> {
    let n = values.len();
    for column in 0..n {
        let pivot = (column..n)
            .find(|&row| !matrix[row][column].is_zero())
            .expect("invertible Bernstein evaluation matrix");
        matrix.swap(column, pivot);
        values.swap(column, pivot);
        let divisor = matrix[column][column].clone();
        for entry in column..n {
            matrix[column][entry] /= &divisor;
        }
        values[column] /= divisor;
        for row in 0..n {
            if row == column {
                continue;
            }
            let factor = matrix[row][column].clone();
            let pivot_row = matrix[column].clone();
            let pivot_value = values[column].clone();
            for entry in column..n {
                matrix[row][entry] -= &factor * &pivot_row[entry];
            }
            values[row] -= factor * pivot_value;
        }
    }
    values
}

fn certify_opposite_edge_cones(
    first: &CellMotion,
    first_side: CellSide,
    second: &CellMotion,
    second_side: CellSide,
    reversed: bool,
) -> bool {
    let p = first.degree_u.max(second.degree_u);
    let degree_s = 4 * p + 1;
    let degree_t = 4;
    let s_values: Vec<_> = (0..=degree_s)
        .map(|i| q(i as i64, degree_s as i64))
        .collect();
    let t_values: Vec<_> = (0..=degree_t)
        .map(|i| q(i as i64, degree_t as i64))
        .collect();
    let mut coefficients = vec![vec![Q::zero(); degree_t + 1]; degree_s + 1];
    for (i, s) in s_values.iter().enumerate() {
        for (j, t) in t_values.iter().enumerate() {
            coefficients[i][j] = edge_side_determinant(first, first_side, s, t);
        }
    }
    let mut first_bernstein = vec![vec![Q::zero(); degree_t + 1]; degree_s + 1];
    for j in 0..=degree_t {
        let values = (0..=degree_s).map(|i| coefficients[i][j].clone()).collect();
        let solved = solve_exact(interpolation_matrix(degree_s), values);
        for i in 0..=degree_s {
            first_bernstein[i][j] = solved[i].clone();
        }
    }
    // The second cell must use the same physical tangent orientation.
    let second_coefficients: Vec<Vec<Q>> = s_values
        .iter()
        .map(|s| {
            t_values
                .iter()
                .map(|t| {
                    let parameter = if reversed { Q::one() - s } else { s.clone() };
                    let value = edge_side_determinant(second, second_side, &parameter, t);
                    if reversed {
                        -value
                    } else {
                        value
                    }
                })
                .collect()
        })
        .collect();
    let mut second_bernstein = vec![vec![Q::zero(); degree_t + 1]; degree_s + 1];
    for j in 0..=degree_t {
        let values = (0..=degree_s)
            .map(|i| second_coefficients[i][j].clone())
            .collect();
        let solved = solve_exact(interpolation_matrix(degree_s), values);
        for i in 0..=degree_s {
            second_bernstein[i][j] = solved[i].clone();
        }
    }
    let signs = |values: &[Vec<Q>]| {
        let positive = values.iter().flatten().all(|value| value >= &Q::zero())
            && values.iter().flatten().any(|value| value > &Q::zero());
        let negative = values.iter().flatten().all(|value| value <= &Q::zero())
            && values.iter().flatten().any(|value| value < &Q::zero());
        (positive, negative)
    };
    let (a_pos, a_neg) = signs(&first_bernstein);
    let (b_pos, b_neg) = signs(&second_bernstein);
    (a_pos && b_neg) || (a_neg && b_pos)
}

mod boundary;
use boundary::{assert_exterior_boundary_cycle, assert_vertex_fans};

fn find_shared_side(first: &CellMotion, second: &CellMotion) -> Option<(CellSide, CellSide, bool)> {
    let sides = [CellSide::U0, CellSide::U1, CellSide::V0, CellSide::V1];
    let matches: Vec<_> = sides
        .iter()
        .flat_map(|&first_side| {
            sides.iter().filter_map(move |&second_side| {
                edge_matches(first, first_side, second, second_side)
                    .map(|reversed| (first_side, second_side, reversed))
            })
        })
        .collect();
    assert!(
        matches.len() <= 1,
        "two cells have ambiguous coincident boundary sides"
    );
    (matches.len() == 1).then(|| matches[0])
}

fn side_forward(side: CellSide) -> bool {
    matches!(side, CellSide::V0 | CellSide::U1)
}

fn prove_shared_edge(
    first: &CellMotion,
    second: &CellMotion,
) -> Option<(CellSide, CellSide, bool)> {
    let (first_side, second_side, reversed) = find_shared_side(first, second)?;
    let opposite_incidence = side_forward(first_side) != (side_forward(second_side) ^ reversed);
    let (first_edge, _) = boundary_and_inward(first, first_side);
    let (second_edge, _) = boundary_and_inward(second, second_side);
    let is_line = same_line_segment_trace(&first_edge, &second_edge, reversed);
    (opposite_incidence
        && certify_opposite_edge_cones(first, first_side, second, second_side, reversed))
    .then_some((first_side, second_side, is_line))
}

fn quadratic_bernstein_values(values: [Q; 3]) -> [Q; 3] {
    let middle = q(2, 1) * &values[1] - (&values[0] + &values[2]) / q(2, 1);
    [values[0].clone(), middle, values[2].clone()]
}

fn controls_on_opposite_sides_of_line(
    first: &CellMotion,
    start: &MovingControl,
    end: &MovingControl,
    second: &CellMotion,
) -> bool {
    let values_for = |cell: &CellMotion| {
        cell.controls
            .iter()
            .map(|control| {
                quadratic_bernstein_values(std::array::from_fn(|sample| {
                    let blend = [Q::zero(), q(1, 2), Q::one()][sample].clone();
                    let point = std::array::from_fn(|axis| {
                        &control.before[axis] * (Q::one() - &blend) + &control.after[axis] * &blend
                    });
                    let start = std::array::from_fn(|axis| {
                        &start.before[axis] * (Q::one() - &blend) + &start.after[axis] * &blend
                    });
                    let end = std::array::from_fn(|axis| {
                        &end.before[axis] * (Q::one() - &blend) + &end.after[axis] * &blend
                    });
                    cross(&start, &end, &point)
                }))
            })
            .flatten()
            .collect::<Vec<_>>()
    };
    let a = values_for(first);
    let b = values_for(second);
    let positive = a.iter().all(|value| value >= &Q::zero())
        && b.iter().all(|value| value <= &Q::zero())
        && a.iter().any(|value| value > &Q::zero())
        && b.iter().any(|value| value < &Q::zero());
    let negative = a.iter().all(|value| value <= &Q::zero())
        && b.iter().all(|value| value >= &Q::zero())
        && a.iter().any(|value| value < &Q::zero())
        && b.iter().any(|value| value > &Q::zero());
    positive || negative
}

fn make_wfr_cells(
    w_source: &Section,
    w_target: &Section,
    f_source: &Section,
    f_target: &Section,
    a: &Q,
    c: &Q,
) -> Vec<CellMotion> {
    let mut cells = section_motions(w_source, w_target);
    cells.extend(section_motions(f_source, f_target));
    let r_start = cells.len();
    let middle = (a + c) / q(2, 1);
    let coords = [c.clone(), middle, a.clone()];
    for u_segment in 0..2 {
        for v_segment in 0..2 {
            let x0 = &coords[2 - u_segment];
            let x1 = &coords[1 - u_segment];
            let y0 = &coords[2 - v_segment];
            let y1 = &coords[1 - v_segment];
            let expected_index = r_start + u_segment * 2 + v_segment;
            assert_eq!(cells.len(), expected_index);
            cells.push(rectangular_cell(x0, x1, y0, y1));
        }
    }
    cells
}

fn classify_shared_interfaces(
    cells: &[CellMotion],
) -> (
    Vec<Vec<CellSide>>,
    BTreeSet<(usize, usize)>,
    Vec<(usize, CellSide, usize, CellSide)>,
) {
    let mut shared_sides = vec![Vec::new(); cells.len()];
    let mut shared_pairs = BTreeSet::new();
    let mut connections = Vec::new();
    for first in 0..cells.len() {
        for second in first + 1..cells.len() {
            if let Some((first_side, second_side, _)) =
                find_shared_side(&cells[first], &cells[second])
            {
                let (_, _, is_line) = prove_shared_edge(&cells[first], &cells[second])
                    .expect("a coincident interface must have opposite Bernstein cones and oriented incidence");
                if is_line {
                    let (edge, _) = boundary_and_inward(&cells[first], first_side);
                    assert!(
                        controls_on_opposite_sides_of_line(
                            &cells[first],
                            edge[0],
                            *edge.last().unwrap(),
                            &cells[second]
                        ),
                        "adjacent cells {first} and {second} do not have opposite exact control-hull halfplanes"
                    );
                }
                assert!(
                    !shared_sides[first].contains(&first_side),
                    "cell {first} side {first_side:?} has multiple neighbors"
                );
                assert!(
                    !shared_sides[second].contains(&second_side),
                    "cell {second} side {second_side:?} has multiple neighbors"
                );
                shared_sides[first].push(first_side);
                shared_sides[second].push(second_side);
                connections.push((first, first_side, second, second_side));
            }
            if find_shared_side(&cells[first], &cells[second]).is_some() {
                shared_pairs.insert((first, second));
            }
        }
    }
    (shared_sides, shared_pairs, connections)
}

fn assert_no_unmatched_intersections(
    cells: &[CellMotion],
    shared_sides: &[Vec<CellSide>],
    shared_pairs: &BTreeSet<(usize, usize)>,
    connections: &[(usize, CellSide, usize, CellSide)],
) {
    let exterior_vertices = assert_exterior_boundary_cycle(&cells, &shared_sides);
    let all_vertices = assert_vertex_fans(&cells, &connections, &exterior_vertices);
    for first in 0..cells.len() {
        for second in first + 1..cells.len() {
            if shared_pairs.contains(&(first, second)) {
                continue;
            }
            if let Some(contact) = vertex_contact_separation(&cells[first], &cells[second]) {
                let common_controls: BTreeSet<_> = cells[first]
                    .controls
                    .iter()
                    .flat_map(|left| {
                        cells[second].controls.iter().filter_map(move |right| {
                            (left.before == right.before && left.after == right.after)
                                .then(|| (left.before.clone(), left.after.clone()))
                        })
                    })
                    .collect();
                assert_eq!(common_controls.len(), 1, "vertex-only contact is ambiguous");
                assert!(
                    all_vertices.contains(&contact),
                    "point contact is not a vertex of the W/F/R complex"
                );
                continue;
            }
            let separate = separated_with_subdivision(&cells[first], &cells[second], 0, 10)
                || separated_with_subdivision(&cells[second], &cells[first], 0, 10);
            assert!(
                separate,
                "section cells {first} and {second} are not proved disjoint across W/F/R; first={:?}; second={:?}",
                cells[first].controls.iter().map(|c| (&c.before, &c.after, &c.weight)).collect::<Vec<_>>(),
                cells[second].controls.iter().map(|c| (&c.before, &c.after, &c.weight)).collect::<Vec<_>>()
            );
        }
    }
}

pub(crate) fn assert_section_partition_disjoint(
    w_source: &Section,
    w_target: &Section,
    f_source: &Section,
    f_target: &Section,
    a: &Q,
    c: &Q,
) {
    // The companion 3D witness is certified before this check. Its positive
    // Jacobians make each parent map orientation preserving over the full
    // height/blend. Exact interface cancellation, opposite Bernstein cones,
    // one connected vertex fan per interior vertex, pairwise separation, and
    // a fixed simple rectangular boundary give the W/F/R disk degree one.
    let cells = make_wfr_cells(w_source, w_target, f_source, f_target, a, c);
    let (shared_sides, shared_pairs, connections) = classify_shared_interfaces(&cells);
    assert_no_unmatched_intersections(&cells, &shared_sides, &shared_pairs, &connections);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjacent_cells_require_an_exact_rail_and_opposite_bernstein_cones() {
        let left = rectangular_cell(&q(0, 1), &q(1, 1), &q(0, 1), &q(1, 1));
        let right = rectangular_cell(&q(1, 1), &q(2, 1), &q(0, 1), &q(1, 1));
        assert_eq!(
            left.controls
                .iter()
                .map(|control| control.before.clone())
                .collect::<Vec<_>>(),
            vec![
                point(q(0, 1), q(0, 1)),
                point(q(0, 1), q(1, 1)),
                point(q(1, 1), q(0, 1)),
                point(q(1, 1), q(1, 1)),
            ]
        );
        assert_eq!(
            find_shared_side(&left, &right),
            Some((CellSide::U1, CellSide::U0, false))
        );
        assert!(prove_shared_edge(&left, &right).is_some());
    }

    #[test]
    fn reversed_rational_rail_uses_its_corresponding_endpoint_gauge() {
        let edge = [
            point(q(0, 1), q(0, 1)),
            point(q(1, 2), q(0, 1)),
            point(q(1, 1), q(0, 1)),
        ];
        let weights = [q(1, 1), q(2, 1), q(3, 1)];
        let make_cell = |reverse: bool| {
            let controls = (0..3)
                .flat_map(|index| {
                    let source = if reverse { 2 - index } else { index };
                    let boundary = edge[source].clone();
                    let inward = point(boundary[0].clone(), q(-1, 1));
                    let weight = if reverse {
                        q(2, 1) * &weights[source]
                    } else {
                        weights[source].clone()
                    };
                    [boundary, inward]
                        .into_iter()
                        .map(move |point| MovingControl {
                            before: point.clone(),
                            after: point,
                            weight: weight.clone(),
                        })
                })
                .collect();
            CellMotion {
                controls,
                degree_u: 2,
            }
        };
        let first = make_cell(false);
        let second = make_cell(true);
        assert_eq!(
            edge_matches(&first, CellSide::V0, &second, CellSide::V0),
            Some(true)
        );
    }
}
