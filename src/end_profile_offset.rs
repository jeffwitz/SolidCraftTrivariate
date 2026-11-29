//! Inward offsets of a counter-clockwise end section with line and circular
//! Bézier edges. Rational radial scaling preserves the arc; integer square-root
//! enclosures bound the miter displacement for non-rational unit normals.

use crate::constraint_system::Ratio;
use crate::edge_treatment::RationalLength;

const NORMAL_SCALE: i128 = 1_000_000;
const BOUND_SCALE: i128 = 1_000_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OffsetProfile {
    /// One offset Bezier control net per input boundary edge.
    pub segments: Vec<Vec<[i64; 3]>>,
    /// Certified upper bound on displacement from the ideal offset contour.
    pub bound: RationalLength,
}

/// One ordered homogeneous planar Bezier edge from the end-plane contour.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ProfileSegment {
    pub controls: Vec<[i64; 3]>,
}

fn ratio(n: i128, d: i128) -> Result<Ratio, &'static str> {
    Ratio::new(n, d)
}

fn add(a: Ratio, b: Ratio) -> Result<Ratio, &'static str> {
    a.checked_add(b)
}
fn sub(a: Ratio, b: Ratio) -> Result<Ratio, &'static str> {
    a.checked_sub(b)
}
fn mul(a: Ratio, b: Ratio) -> Result<Ratio, &'static str> {
    a.checked_mul(b)
}
fn div(a: Ratio, b: Ratio) -> Result<Ratio, &'static str> {
    a.checked_div(b)
}

fn isqrt(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1_u128 << ((128 - n.leading_zeros() as usize + 1) / 2);
    loop {
        let y = (x + n / x) / 2;
        if y >= x {
            return x;
        }
        x = y;
    }
}

#[derive(Clone, Copy)]
struct EdgeNormal {
    x: Ratio,
    y: Ratio,
    error_l1: Ratio,
    dx: i128,
    dy: i128,
    length_sq: u128,
}

fn abs_ratio(value: Ratio) -> Result<Ratio, &'static str> {
    if value.numerator() < 0 {
        ratio(
            value
                .numerator()
                .checked_neg()
                .ok_or("offset magnitude overflow")?,
            value.denominator(),
        )
    } else {
        Ok(value)
    }
}

fn ceil_ratio(value: Ratio, scale: i128) -> Result<i128, &'static str> {
    let scaled = value
        .numerator()
        .checked_mul(scale)
        .ok_or("offset certificate overflow")?;
    let d = value.denominator();
    let q = scaled.div_euclid(d);
    if scaled.rem_euclid(d) == 0 {
        Ok(q)
    } else {
        q.checked_add(1).ok_or("offset certificate overflow")
    }
}

fn normal(dx: i128, dy: i128) -> Result<EdgeNormal, &'static str> {
    let length_sq = dx
        .checked_mul(dx)
        .and_then(|x| dy.checked_mul(dy).and_then(|y| x.checked_add(y)))
        .ok_or("profile edge length overflow")? as u128;
    if length_sq == 0 {
        return Err("closed profile contains a zero-length edge");
    }
    let length = isqrt(length_sq);
    if length.checked_mul(length) == Some(length_sq) {
        let l = i128::try_from(length).map_err(|_| "profile edge length exceeds range")?;
        return Ok(EdgeNormal {
            x: ratio(-dy, l)?,
            y: ratio(dx, l)?,
            error_l1: Ratio::zero(),
            dx,
            dy,
            length_sq,
        });
    }
    let scaled_sq = length_sq
        .checked_mul((NORMAL_SCALE * NORMAL_SCALE) as u128)
        .ok_or("profile normal interval overflow")?;
    let lower = isqrt(scaled_sq);
    let lower_i = i128::try_from(lower).map_err(|_| "profile normal interval exceeds range")?;
    let q = NORMAL_SCALE;
    let normal_x = dy.checked_neg().ok_or("profile normal overflow")?;
    let normal_y = dx;
    let nx_num = normal_x
        .checked_mul(q)
        .and_then(|v| v.checked_mul(q))
        .ok_or("profile normal overflow")?;
    let ny_num = normal_y
        .checked_mul(q)
        .and_then(|v| v.checked_mul(q))
        .ok_or("profile normal overflow")?;
    let round = |n: i128| -> Result<i128, &'static str> {
        let den = lower_i;
        let half = den / 2;
        let magnitude = n
            .unsigned_abs()
            .checked_add(half as u128)
            .ok_or("profile normal overflow")?
            / den as u128;
        let magnitude = i128::try_from(magnitude).map_err(|_| "profile normal exceeds range")?;
        if n < 0 {
            magnitude.checked_neg().ok_or("profile normal overflow")
        } else {
            Ok(magnitude)
        }
    };
    let x_num = round(nx_num)?;
    let y_num = round(ny_num)?;
    let x = ratio(x_num, q)?;
    let y = ratio(y_num, q)?;

    // The true length is in [lower/Q, (lower+1)/Q]. Compare the rational
    // approximation against both endpoints to bound each component error.
    let component_error = |delta: i128| -> Result<Ratio, &'static str> {
        // Bounding normalized component directly avoids relying on rounded
        // floating point: |v/sqrt(L2)-vQ/S| is enclosed by interval endpoints.
        let exact_lo = ratio(
            delta.checked_mul(q).ok_or("normal bound overflow")?,
            lower_i.checked_add(1).ok_or("normal bound overflow")?,
        )?;
        let exact_hi = ratio(
            delta.checked_mul(q).ok_or("normal bound overflow")?,
            lower_i,
        )?;
        let proposed = ratio(
            round(
                delta
                    .checked_mul(q)
                    .and_then(|v| v.checked_mul(q))
                    .ok_or("normal bound overflow")?,
            )?,
            q,
        )?;
        let e1 = abs_ratio(sub(proposed, exact_lo)?)?;
        let e2 = abs_ratio(sub(proposed, exact_hi)?)?;
        // max without structural Ratio ordering
        Ok(if e1.cmp_value(&e2).is_ge() { e1 } else { e2 })
    };
    let ex = component_error(normal_x)?;
    let ey = component_error(normal_y)?;
    Ok(EdgeNormal {
        x,
        y,
        error_l1: add(ex, ey)?,
        dx,
        dy,
        length_sq,
    })
}

fn cross(a: [Ratio; 2], b: [Ratio; 2]) -> Result<Ratio, &'static str> {
    sub(mul(a[0], b[1])?, mul(a[1], b[0])?)
}

fn as_homogeneous(x: Ratio, y: Ratio) -> Result<[i64; 3], &'static str> {
    let gcd = |mut a: u128, mut b: u128| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    };
    let common = x
        .denominator()
        .checked_div(gcd(x.denominator() as u128, y.denominator() as u128) as i128)
        .and_then(|v| v.checked_mul(y.denominator()))
        .ok_or("offset homogeneous scale overflow")?;
    let xn = x
        .numerator()
        .checked_mul(common / x.denominator())
        .ok_or("offset homogeneous coordinate overflow")?;
    let yn = y
        .numerator()
        .checked_mul(common / y.denominator())
        .ok_or("offset homogeneous coordinate overflow")?;
    let g = gcd(gcd(xn.unsigned_abs(), yn.unsigned_abs()), common as u128);
    let g = i128::try_from(g).map_err(|_| "offset homogeneous normalization overflow")?;
    Ok([
        i64::try_from(xn / g).map_err(|_| "offset homogeneous coordinate exceeds i64")?,
        i64::try_from(yn / g).map_err(|_| "offset homogeneous coordinate exceeds i64")?,
        i64::try_from(common / g).map_err(|_| "offset homogeneous weight exceeds i64")?,
    ])
}

fn ratio_net(points: Vec<[Ratio; 3]>) -> Result<Vec<[i64; 3]>, &'static str> {
    let gcd = |mut a: u128, mut b: u128| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    };
    let mut scale = 1_i128;
    for point in &points {
        for value in point {
            scale = scale
                .checked_div(
                    i128::try_from(gcd(scale as u128, value.denominator() as u128))
                        .map_err(|_| "profile net scale overflow")?,
                )
                .and_then(|v| v.checked_mul(value.denominator()))
                .ok_or("profile net common scale overflow")?;
        }
    }
    points
        .iter()
        .map(|point| {
            let mut out = [0_i64; 3];
            for i in 0..3 {
                let value = point[i]
                    .numerator()
                    .checked_mul(scale / point[i].denominator())
                    .ok_or("profile net coordinate overflow")?;
                out[i] = i64::try_from(value).map_err(|_| "profile net coordinate exceeds i64")?;
            }
            Ok(out)
        })
        .collect()
}

fn exact_sqrt(value: Ratio) -> Result<Ratio, &'static str> {
    if value.numerator() <= 0 {
        return Err("circular offset radius must be positive");
    }
    let n = value.numerator() as u128;
    let d = value.denominator() as u128;
    let sn = isqrt(n);
    let sd = isqrt(d);
    if sn * sn != n || sd * sd != d {
        return Err("circular offset radius is outside the rational coefficient field");
    }
    ratio(
        i128::try_from(sn).map_err(|_| "circle radius overflow")?,
        i128::try_from(sd).map_err(|_| "circle radius overflow")?,
    )
}

fn offset_circle_controls(
    controls: &[[i64; 3]],
    center: [Ratio; 2],
    radius_squared: Ratio,
    distance: Ratio,
) -> Result<Vec<[i64; 3]>, &'static str> {
    let radius = exact_sqrt(radius_squared)?;
    let inner_radius = sub(radius, distance)?;
    if inner_radius.numerator() < 0 {
        return Err("inward offset collapses the circular profile");
    }
    // At the exact limiting offset the entire rational arc maps to its
    // center. Keep its original control count as an exactly constant edge so
    // the cap sweep can propagate the pole as a collapsed face boundary.
    if inner_radius.numerator() == 0 {
        return controls
            .iter()
            .map(|_| as_homogeneous(center[0], center[1]))
            .collect();
    }
    let factor = div(inner_radius, radius)?;
    let ratios = controls
        .iter()
        .map(|point| {
            if point[2] <= 0 {
                return Err("profile control weights must be positive");
            }
            let w = ratio(i128::from(point[2]), 1)?;
            let x = add(
                mul(center[0], w)?,
                mul(
                    factor,
                    sub(ratio(i128::from(point[0]), 1)?, mul(center[0], w)?)?,
                )?,
            )?;
            let y = add(
                mul(center[1], w)?,
                mul(
                    factor,
                    sub(ratio(i128::from(point[1]), 1)?, mul(center[1], w)?)?,
                )?,
            )?;
            Ok([x, y, w])
        })
        .collect::<Result<Vec<_>, _>>()?;
    ratio_net(ratios)
}

fn integer_endpoint(point: [i64; 3]) -> Result<[i64; 2], &'static str> {
    if point[2] <= 0 || point[0] % point[2] != 0 || point[1] % point[2] != 0 {
        return Err("profile edge endpoints must be integral millimetres");
    }
    Ok([point[0] / point[2], point[1] / point[2]])
}

fn offset_line_controls(
    controls: &[[i64; 3]],
    distance: Ratio,
) -> Result<(Vec<[i64; 3]>, EdgeNormal), &'static str> {
    let a = integer_endpoint(controls[0])?;
    let b = integer_endpoint(*controls.last().ok_or("empty profile edge")?)?;
    let dx = i128::from(b[0]) - i128::from(a[0]);
    let dy = i128::from(b[1]) - i128::from(a[1]);
    let unit = normal(dx, dy)?;
    let ratios = controls
        .iter()
        .map(|point| {
            if point[2] <= 0 {
                return Err("profile control weights must be positive");
            }
            let w = ratio(i128::from(point[2]), 1)?;
            let x = add(
                ratio(i128::from(point[0]), 1)?,
                mul(mul(distance, unit.x)?, w)?,
            )?;
            let y = add(
                ratio(i128::from(point[1]), 1)?,
                mul(mul(distance, unit.y)?, w)?,
            )?;
            Ok([x, y, w])
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok((ratio_net(ratios)?, unit))
}

fn line_intersection(
    first: [i64; 3],
    first_dir: [i128; 2],
    second: [i64; 3],
    second_dir: [i128; 2],
) -> Result<[i64; 3], &'static str> {
    let point = |p: [i64; 3]| -> Result<[Ratio; 2], &'static str> {
        if p[2] <= 0 {
            return Err("offset endpoint weight must be positive");
        }
        Ok([
            ratio(i128::from(p[0]), i128::from(p[2]))?,
            ratio(i128::from(p[1]), i128::from(p[2]))?,
        ])
    };
    let a = point(first)?;
    let b = point(second)?;
    let u = [ratio(first_dir[0], 1)?, ratio(first_dir[1], 1)?];
    let v = [ratio(second_dir[0], 1)?, ratio(second_dir[1], 1)?];
    let den = cross(u, v)?;
    if den.numerator() == 0 {
        return Err("profile miter lines are parallel");
    }
    let t = div(cross([sub(b[0], a[0])?, sub(b[1], a[1])?], v)?, den)?;
    as_homogeneous(add(a[0], mul(t, u[0])?)?, add(a[1], mul(t, u[1])?)?)
}

fn replace_line_endpoint(
    segment: &mut Vec<[i64; 3]>,
    at_end: bool,
    point: [i64; 3],
) -> Result<(), &'static str> {
    let index = if at_end { segment.len() - 1 } else { 0 };
    let weight = ratio(i128::from(segment[index][2]), 1)?;
    let px = ratio(i128::from(point[0]), i128::from(point[2]))?;
    let py = ratio(i128::from(point[1]), i128::from(point[2]))?;
    let mut ratios = segment
        .iter()
        .map(|p| {
            Ok([
                ratio(i128::from(p[0]), 1)?,
                ratio(i128::from(p[1]), 1)?,
                ratio(i128::from(p[2]), 1)?,
            ])
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    ratios[index] = [mul(px, weight)?, mul(py, weight)?, weight];
    *segment = ratio_net(ratios)?;
    Ok(())
}

fn source_join_matches(
    line: &ProfileSegment,
    arc: &ProfileSegment,
    at_line_end: bool,
    center: [Ratio; 2],
) -> Result<bool, &'static str> {
    let a = integer_endpoint(if at_line_end {
        *line.controls.last().ok_or("empty line")?
    } else {
        line.controls[0]
    })?;
    let radial = [
        sub(ratio(i128::from(a[0]), 1)?, center[0])?,
        sub(ratio(i128::from(a[1]), 1)?, center[1])?,
    ];
    let start = integer_endpoint(arc.controls[0])?;
    let end = integer_endpoint(*arc.controls.last().ok_or("empty arc")?)?;
    if (at_line_end && a != start) || (!at_line_end && a != end) {
        return Ok(false);
    }
    let first = integer_endpoint(line.controls[0])?;
    let last = integer_endpoint(*line.controls.last().ok_or("empty line")?)?;
    let tangent = [
        ratio(i128::from(last[0] - first[0]), 1)?,
        ratio(i128::from(last[1] - first[1]), 1)?,
    ];
    Ok(add(mul(tangent[0], radial[0])?, mul(tangent[1], radial[1])?)?.numerator() == 0)
}

fn circle_arc_is_convex_ccw(
    segment: &ProfileSegment,
    center: [Ratio; 2],
) -> Result<bool, &'static str> {
    let first = segment
        .controls
        .first()
        .ok_or("empty circular profile edge")?;
    let next = *segment
        .controls
        .get(1)
        .ok_or("circular profile edge has no tangent control")?;
    if first[2] <= 0 || next[2] <= 0 {
        return Err("circular profile edge has a nonpositive weight");
    }
    let p = [
        ratio(i128::from(first[0]), i128::from(first[2]))?,
        ratio(i128::from(first[1]), i128::from(first[2]))?,
    ];
    let q = [
        ratio(i128::from(next[0]), i128::from(next[2]))?,
        ratio(i128::from(next[1]), i128::from(next[2]))?,
    ];
    let radial = [sub(p[0], center[0])?, sub(p[1], center[1])?];
    let tangent = [sub(q[0], p[0])?, sub(q[1], p[1])?];
    Ok(cross(radial, tangent)?.numerator() > 0)
}

fn rebuild_offset_line(
    source: &ProfileSegment,
    target: &[[i64; 3]],
) -> Result<Vec<[i64; 3]>, &'static str> {
    let a = integer_endpoint(source.controls[0])?;
    let b = integer_endpoint(*source.controls.last().ok_or("empty source line")?)?;
    let axis = if b[0] != a[0] { 0 } else { 1 };
    let start = [
        ratio(i128::from(target[0][0]), i128::from(target[0][2]))?,
        ratio(i128::from(target[0][1]), i128::from(target[0][2]))?,
    ];
    let end = [
        ratio(
            i128::from(target[target.len() - 1][0]),
            i128::from(target[target.len() - 1][2]),
        )?,
        ratio(
            i128::from(target[target.len() - 1][1]),
            i128::from(target[target.len() - 1][2]),
        )?,
    ];
    let source_extent = i128::from(b[axis]) - i128::from(a[axis]);
    if source_extent == 0 {
        return Err("line source parameter direction is degenerate");
    }
    let out = source
        .controls
        .iter()
        .map(|p| {
            let weight = ratio(i128::from(p[2]), 1)?;
            let parameter = div(
                sub(
                    ratio(i128::from(p[axis]), i128::from(p[2]))?,
                    ratio(i128::from(a[axis]), 1)?,
                )?,
                ratio(source_extent, 1)?,
            )?;
            let x = mul(
                weight,
                add(start[0], mul(parameter, sub(end[0], start[0])?)?)?,
            )?;
            let y = mul(
                weight,
                add(start[1], mul(parameter, sub(end[1], start[1])?)?)?,
            )?;
            Ok([x, y, weight])
        })
        .collect::<Result<Vec<_>, _>>()?;
    ratio_net(out)
}

fn miter_error_bound(
    first: EdgeNormal,
    second: EdgeNormal,
    distance: Ratio,
) -> Result<Ratio, &'static str> {
    let turn = first
        .dx
        .checked_mul(second.dy)
        .and_then(|v| {
            first
                .dy
                .checked_mul(second.dx)
                .and_then(|w| v.checked_sub(w))
        })
        .ok_or("miter angle overflow")?
        .unsigned_abs();
    if turn == 0 {
        return Err("profile miter lines are parallel");
    }
    let l1 = isqrt(first.length_sq)
        .checked_add(1)
        .ok_or("miter bound overflow")?;
    let l2 = isqrt(second.length_sq)
        .checked_add(1)
        .ok_or("miter bound overflow")?;
    let product = l1.checked_mul(l2).ok_or("miter bound overflow")?;
    let sine_lower = ratio(
        i128::try_from(turn).map_err(|_| "miter angle exceeds range")?,
        i128::try_from(product).map_err(|_| "miter bound exceeds range")?,
    )?;
    let errors = add(first.error_l1, second.error_l1)?;
    div(mul(ratio(2, 1)?, mul(distance, errors)?)?, sine_lower)
}

/// Offset rational line and circular-Bezier edges of a convex closed contour.
/// Circular arcs are recognized from their exact homogeneous conic identity;
/// unsupported curves and non-rational radii refuse atomically.
pub fn offset_closed_profile(
    segments: &[ProfileSegment],
    inward_distance: RationalLength,
) -> Result<OffsetProfile, &'static str> {
    if segments.len() < 3 {
        return Err("profile requires at least three ordered edges");
    }
    let mut output_segments = Vec::with_capacity(segments.len());
    let mut line_flags = Vec::with_capacity(segments.len());
    let mut directions = Vec::with_capacity(segments.len());
    let mut normals = Vec::with_capacity(segments.len());
    let mut circle_centers = Vec::with_capacity(segments.len());
    let mut max_bound = RationalLength {
        numerator: 0,
        denominator: 1,
    };
    for segment in segments {
        if segment.controls.len() < 2 || segment.controls.len() > 4 {
            return Err("profile edge degree must be one through three");
        }
        let controls4: Vec<[i128; 4]> = segment
            .controls
            .iter()
            .map(|p| [i128::from(p[0]), i128::from(p[1]), 0, i128::from(p[2])])
            .collect();
        let span = crate::edge_ops::curves::RationalBezierSpan {
            degree: segment.controls.len() - 1,
            controls: controls4,
        };
        let classification = crate::edge_ops::curves::classify_curve(&span)
            .map_err(|_| "profile curve classification was indeterminate")?;
        match classification.geometry {
            crate::edge_ops::curves::CurveGeometry::Line { .. } => {
                let (shifted, unit) = offset_line_controls(
                    &segment.controls,
                    ratio(
                        i128::from(inward_distance.numerator),
                        i128::from(inward_distance.denominator),
                    )?,
                )?;
                if unit.error_l1.numerator() != 0 {
                    let local = mul(
                        ratio(
                            i128::from(inward_distance.numerator),
                            i128::from(inward_distance.denominator),
                        )?,
                        unit.error_l1,
                    )?;
                    if local
                        .cmp_value(&ratio(
                            i128::from(max_bound.numerator),
                            i128::from(max_bound.denominator),
                        )?)
                        .is_gt()
                    {
                        max_bound = RationalLength {
                            numerator: i64::try_from(local.numerator())
                                .map_err(|_| "offset bound exceeds i64")?,
                            denominator: i64::try_from(local.denominator())
                                .map_err(|_| "offset bound denominator exceeds i64")?,
                        };
                    }
                }
                let a = integer_endpoint(segment.controls[0])?;
                let b = integer_endpoint(*segment.controls.last().ok_or("empty profile edge")?)?;
                output_segments.push(shifted);
                line_flags.push(true);
                directions.push([
                    i128::from(b[0]) - i128::from(a[0]),
                    i128::from(b[1]) - i128::from(a[1]),
                ]);
                normals.push(unit);
                circle_centers.push(None);
            }
            crate::edge_ops::curves::CurveGeometry::CircularArc {
                center,
                radius_squared,
                ..
            } => {
                if center[2].numerator() != 0 || radius_squared.numerator() <= 0 {
                    return Err("profile arc is not planar in the end plane");
                }
                if !circle_arc_is_convex_ccw(segment, [center[0], center[1]])? {
                    return Err(
                        "circular profile arc is not convex in the selected contour orientation",
                    );
                }
                let shifted = offset_circle_controls(
                    &segment.controls,
                    [center[0], center[1]],
                    radius_squared,
                    ratio(
                        i128::from(inward_distance.numerator),
                        i128::from(inward_distance.denominator),
                    )?,
                )?;
                output_segments.push(shifted);
                line_flags.push(false);
                directions.push([0, 0]);
                normals.push(EdgeNormal {
                    x: Ratio::zero(),
                    y: Ratio::zero(),
                    error_l1: Ratio::zero(),
                    dx: 0,
                    dy: 0,
                    length_sq: 1,
                });
                circle_centers.push(Some([center[0], center[1]]));
            }
            crate::edge_ops::curves::CurveGeometry::GeneralRational => {
                return Err("profile contains an unsupported noncircular curve")
            }
        }
    }
    for i in 0..segments.len() {
        let previous = (i + segments.len() - 1) % segments.len();
        let left = *output_segments[previous]
            .last()
            .ok_or("empty offset edge")?;
        let right = output_segments[i][0];
        if (0..2).all(|a| {
            i128::from(left[a]) * i128::from(right[2]) == i128::from(right[a]) * i128::from(left[2])
        }) {
            continue;
        }
        if line_flags[previous] && line_flags[i] {
            let miter = line_intersection(left, directions[previous], right, directions[i])?;
            replace_line_endpoint(&mut output_segments[previous], true, miter)?;
            replace_line_endpoint(&mut output_segments[i], false, miter)?;
            let corner_bound = miter_error_bound(
                normals[previous],
                normals[i],
                ratio(
                    i128::from(inward_distance.numerator),
                    i128::from(inward_distance.denominator),
                )?,
            )?;
            if corner_bound
                .cmp_value(&ratio(
                    i128::from(max_bound.numerator),
                    i128::from(max_bound.denominator),
                )?)
                .is_gt()
            {
                max_bound = RationalLength {
                    numerator: i64::try_from(corner_bound.numerator())
                        .map_err(|_| "miter bound exceeds i64")?,
                    denominator: i64::try_from(corner_bound.denominator())
                        .map_err(|_| "miter bound denominator exceeds i64")?,
                };
            }
        } else if line_flags[previous] && circle_centers[i].is_some() {
            let center = circle_centers[i].ok_or("missing circular center")?;
            if !source_join_matches(&segments[previous], &segments[i], true, center)? {
                return Err("source line-arc join is not tangent");
            }
            replace_line_endpoint(&mut output_segments[previous], true, right)?;
        } else if circle_centers[previous].is_some() && line_flags[i] {
            let center = circle_centers[previous].ok_or("missing circular center")?;
            if !source_join_matches(&segments[i], &segments[previous], false, center)? {
                return Err("source arc-line join is not tangent");
            }
            replace_line_endpoint(&mut output_segments[i], false, left)?;
        } else {
            return Err("offset curved junction is not supported");
        }
    }
    for (i, segment) in segments.iter().enumerate() {
        if line_flags[i] {
            output_segments[i] = rebuild_offset_line(segment, &output_segments[i])?;
        }
    }
    let bound_value = ratio(
        i128::from(max_bound.numerator),
        i128::from(max_bound.denominator),
    )?;
    let bound_nano = ceil_ratio(bound_value, BOUND_SCALE)?;
    max_bound = RationalLength {
        numerator: i64::try_from(bound_nano).map_err(|_| "offset bound exceeds i64")?,
        denominator: i64::try_from(BOUND_SCALE).map_err(|_| "offset bound scale exceeds i64")?,
    };
    let allowed = ratio(
        crate::tolerance::APPROX.numerator,
        crate::tolerance::APPROX.denominator,
    )?;
    if bound_value.cmp_value(&allowed).is_gt() {
        return Err("certified offset exceeds APPROX");
    }
    Ok(OffsetProfile {
        segments: output_segments,
        bound: max_bound,
    })
}
