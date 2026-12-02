use super::*;

pub(super) fn certify_body(value: &NurbsBody) {
    let report = value.validate_structure().unwrap();
    assert_eq!(report.parents, 4);
    for parent in &value.parents {
        for span in parent.extract_bezier().unwrap() {
            let certificate = certify_spatial(
                span.block.degrees,
                &span.block.controls,
                CertificateBudget::default(),
            );
            assert_eq!(
                certificate.status,
                CertificateStatus::Valid,
                "{} {:?}",
                parent.id,
                span.domain
            );
        }
    }
}

fn assert_boundary_face_equal(
    source: &NurbsVolume,
    target: &NurbsVolume,
    axis: usize,
    upper: bool,
) {
    let source_cells = source.extract_bezier().unwrap();
    let target_cells = target.extract_bezier().unwrap();
    assert_eq!(source_cells.len(), target_cells.len());
    let domain_start = source.knots[axis][source.degrees[axis]];
    let domain_end = source.knots[axis][source.shape[axis]];
    for (source_cell, target_cell) in source_cells.iter().zip(&target_cells) {
        assert_eq!(source_cell.domain, target_cell.domain);
        if (upper && source_cell.domain[axis][1] != domain_end)
            || (!upper && source_cell.domain[axis][0] != domain_start)
        {
            continue;
        }
        let degree = source_cell.block.degrees;
        assert_eq!(degree, target_cell.block.degrees);
        let fixed = usize::from(upper);
        let controls = |cell: &solidcraft_trivariate::nurbs_volume::BezierCellView| {
            let mut selected = Vec::new();
            for i in 0..=degree[0] {
                for j in 0..=degree[1] {
                    for k in 0..=degree[2] {
                        let at = [i, j, k];
                        if at[axis] == fixed {
                            selected.push(cell.block.controls[(i * 2 + j) * 2 + k]);
                        }
                    }
                }
            }
            selected
        };
        let a = controls(source_cell);
        let b = controls(target_cell);
        assert_eq!(a.len(), b.len());
        let reference_a = a[0];
        let reference_b = b[0];
        for (control_a, control_b) in a.iter().zip(&b) {
            for component in 0..4 {
                assert_eq!(
                    i128::from(control_a[component]) * i128::from(reference_b[3]),
                    i128::from(control_b[component]) * i128::from(reference_a[3]),
                    "boundary face {axis}={upper} changed on span {:?}",
                    source_cell.domain,
                );
            }
        }
    }
}

pub(super) fn assert_lower_external_traces_fixed(source: &NurbsBody, target: &NurbsBody) {
    for id in ["W_lower", "F_lower", "R_lower"] {
        assert_boundary_face_equal(
            source.parent(id).unwrap(),
            target.parent(id).unwrap(),
            2,
            false,
        );
    }
    assert_boundary_face_equal(
        source.parent("W_lower").unwrap(),
        target.parent("W_lower").unwrap(),
        1,
        false,
    );
    for id in ["W_lower", "F_lower"] {
        for upper in [false, true] {
            assert_boundary_face_equal(
                source.parent(id).unwrap(),
                target.parent(id).unwrap(),
                0,
                upper,
            );
        }
    }
    for axis in [0, 1] {
        assert_boundary_face_equal(
            source.parent("R_lower").unwrap(),
            target.parent("R_lower").unwrap(),
            axis,
            false,
        );
    }
    assert_eq!(
        source.parent("R_lower").unwrap(),
        target.parent("R_lower").unwrap(),
        "the remaining domain D is unchanged"
    );
}

fn cross(a: &Point, b: &Point, c: &Point) -> Q {
    let abx = &b[0] - &a[0];
    let aby = &b[1] - &a[1];
    let bcx = &c[0] - &b[0];
    let bcy = &c[1] - &b[1];
    abx * bcy - aby * bcx
}

fn lerp_point(a: &Point, b: &Point, t: &Q) -> Point {
    std::array::from_fn(|axis| &a[axis] * (Q::one() - t) + &b[axis] * t)
}

fn quad_at(before: &Section, after: &Section, span: usize, t: &Q) -> [Point; 4] {
    let inner0 = lerp_point(&before[span][0].point, &after[span][0].point, t);
    let inner1 = lerp_point(&before[span + 1][0].point, &after[span + 1][0].point, t);
    let outer1 = lerp_point(&before[span + 1][1].point, &after[span + 1][1].point, t);
    let outer0 = lerp_point(&before[span][1].point, &after[span][1].point, t);
    [inner0, inner1, outer1, outer0]
}

fn quadratic_bernstein(values: [Q; 3]) -> [Q; 3] {
    [
        values[0].clone(),
        q(2, 1) * &values[1] - (&values[0] + &values[2]) / q(2, 1),
        values[2].clone(),
    ]
}

#[derive(Clone)]
struct CellMotion {
    before: [Point; 4],
    after: [Point; 4],
}

fn section_motions(before: &Section, after: &Section) -> Vec<CellMotion> {
    (0..before.len() - 1)
        .map(|span| CellMotion {
            before: quad_at(before, after, span, &Q::zero()),
            after: quad_at(before, after, span, &Q::one()),
        })
        .collect()
}

fn motion_at(motion: &CellMotion, t: &Q) -> [Point; 4] {
    std::array::from_fn(|index| lerp_point(&motion.before[index], &motion.after[index], t))
}

fn separates_for_blend(fixed: &CellMotion, moving: &CellMotion) -> bool {
    let parameters = [Q::zero(), q(1, 2), Q::one()];
    (0..4).any(|edge| {
        let signs: Vec<[Q; 3]> = (0..4)
            .map(|vertex| {
                quadratic_bernstein(std::array::from_fn(|sample| {
                    let t = &parameters[sample];
                    let fixed = motion_at(fixed, t);
                    let moving = motion_at(moving, t);
                    cross(&fixed[edge], &fixed[(edge + 1) % 4], &moving[vertex])
                }))
            })
            .collect();
        let positive = signs
            .iter()
            .all(|polynomial| polynomial.iter().all(|v| v > &Q::zero()));
        let negative = signs
            .iter()
            .all(|polynomial| polynomial.iter().all(|v| v < &Q::zero()));
        positive || negative
    })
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
                before: [
                    point(x0.clone(), y0.clone()),
                    point(x1.clone(), y0.clone()),
                    point(x1.clone(), y1.clone()),
                    point(x0.clone(), y1.clone()),
                ],
                after: [
                    point(x0.clone(), y0.clone()),
                    point(x1.clone(), y0.clone()),
                    point(x1.clone(), y1.clone()),
                    point(x0.clone(), y1.clone()),
                ],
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
            assert!(
                separates_for_blend(&cells[first], &cells[second])
                    || separates_for_blend(&cells[second], &cells[first]),
                "section cells {first} and {second} are not proved disjoint across W/F/R"
            );
        }
    }
}

pub(super) fn assert_ruled_cells_stay_strictly_convex(before: &Section, after: &Section) {
    assert_eq!(before.len(), after.len());
    let count = before.len() - 1;
    for span in 0..count {
        let at_zero = quad_at(before, after, span, &Q::zero());
        let at_half = quad_at(before, after, span, &q(1, 2));
        let at_one = quad_at(before, after, span, &Q::one());
        for corner in 0..4 {
            let a = &at_zero[corner];
            let b = &at_zero[(corner + 1) % 4];
            let c = &at_zero[(corner + 2) % 4];
            let a_half = &at_half[corner];
            let b_half = &at_half[(corner + 1) % 4];
            let c_half = &at_half[(corner + 2) % 4];
            let a_one = &at_one[corner];
            let b_one = &at_one[(corner + 1) % 4];
            let c_one = &at_one[(corner + 2) % 4];
            let b0 = cross(a, b, c);
            let b2 = cross(a_one, b_one, c_one);
            let b1 = q(2, 1) * cross(a_half, b_half, c_half) - (&b0 + &b2) / q(2, 1);
            assert!(b0 > Q::zero(), "span {span} has nonpositive source turn");
            assert!(
                b1 > Q::zero(),
                "span {span} has nonpositive transition Bernstein turn"
            );
            assert!(b2 > Q::zero(), "span {span} has nonpositive target turn");
        }
    }
}

fn big_ratio(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn cell_determinant(
    cell: &solidcraft_trivariate::nurbs_volume::BezierCellView,
    local: [Q; 3],
) -> Q {
    assert_eq!(cell.block.degrees, [1, 1, 1]);
    let at = |i: usize, j: usize, k: usize| {
        let control = cell.block.controls[(i * 2 + j) * 2 + k];
        assert!(cell
            .block
            .controls
            .iter()
            .all(|other| other[3] == control[3]));
        std::array::from_fn::<_, 3, _>(|axis| Q::new(control[axis].into(), control[3].into()))
    };
    let basis = local.each_ref().map(|t| [Q::one() - t, t.clone()]);
    let point = |i: usize, j: usize, k: usize| at(i, j, k);
    let d: [[Q; 3]; 3] = std::array::from_fn(|axis| {
        std::array::from_fn(|component| {
            let mut value = Q::zero();
            for i in 0..2 {
                for j in 0..2 {
                    for k in 0..2 {
                        let coords = [i, j, k];
                        if coords[axis] != 0 {
                            continue;
                        }
                        let mut upper = coords;
                        upper[axis] = 1;
                        let lower_point = point(coords[0], coords[1], coords[2]);
                        let upper_point = point(upper[0], upper[1], upper[2]);
                        let factor = (0..3)
                            .filter(|&other| other != axis)
                            .fold(Q::one(), |factor, other| {
                                factor * &basis[other][coords[other]]
                            });
                        value +=
                            (upper_point[component].clone() - &lower_point[component]) * factor;
                    }
                }
            }
            value
        })
    });
    let cross = [
        &d[1][1] * &d[2][2] - &d[1][2] * &d[2][1],
        &d[1][2] * &d[2][0] - &d[1][0] * &d[2][2],
        &d[1][0] * &d[2][1] - &d[1][1] * &d[2][0],
    ];
    (0..3).map(|axis| &d[0][axis] * &cross[axis]).sum()
}

/// Exact tensor Simpson integration on each extracted degree-(1,1,1) span.
/// Evaluate each local Bezier map so knot endpoints use the span's own
/// one-sided derivative rather than the parent evaluator's right derivative.
pub(super) fn stored_volume(parent: &NurbsVolume) -> Q {
    let weights = [q(1, 6), q(4, 6), q(1, 6)];
    let nodes = [ratio(0, 1), ratio(1, 2), ratio(1, 1)];
    let mut total = Q::zero();
    let cells = parent.extract_bezier().unwrap();
    for cell in &cells {
        assert_eq!(cell.block.degrees, [1, 1, 1]);
        let mut cell_volume = Q::zero();
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let local = [
                        big_ratio(nodes[i]),
                        big_ratio(nodes[j]),
                        big_ratio(nodes[k]),
                    ];
                    let value = cell_determinant(cell, local);
                    assert!(value > Q::zero());
                    cell_volume += &weights[i] * &weights[j] * &weights[k] * value;
                }
            }
        }
        total += cell_volume;
    }
    total
}

pub(super) fn body_volume(value: &NurbsBody, ids: &[&str]) -> Q {
    ids.iter()
        .map(|id| stored_volume(value.parent(id).unwrap()))
        .sum()
}
