//! Parametric edge treatments on rational swept Bezier volumes.
//!
//! The selected boundary is a rational Bezier curve of degree one through
//! three.  The two transverse directions are linear and describe an
//! orthogonal, constant-width frame along that curve.  The fillet/chamfer is
//! built in this local frame and composed with the original rational curve;
//! the parent volume identity is retained and the two Bezier spans are joined
//! as one NURBS volume by the caller.
//!
//! This is deliberately a kernel constructor, not a SolidCraft UI workaround.
//! A non-sweep section or a frame that exceeds the declared 0.001 mm sampled
//! frame tolerance is refused transactionally.  Tangency at the contact rail
//! may give a zero Jacobian there; this module does not classify that as an
//! automatic IGA failure.

use crate::{
    bracket::BracketBlock,
    edge_treatment::{
        treat_orthogonal_prism_corner_with_contact_rail, EdgeTreatment, RationalLength,
    },
    edge_treatment_complex::CellEdge,
};

const FRAME_LENGTH_TOLERANCE_MM: f64 = 5.0e-4;
const FRAME_ANGLE_TOLERANCE: f64 = 1.0e-8;
const FRAME_SAMPLES: usize = 64;
type QuantizedNetSet = Vec<Vec<[i64; 4]>>;

/// A two-span result in the original parent parameterization.
#[derive(Debug, Clone)]
pub struct ParametricEdgeTreatment {
    /// Bezier spans in join order.  Their IDs are temporary span IDs; the
    /// caller keeps the original design-volume ID as the NURBS parent ID.
    pub spans: Vec<BracketBlock>,
    /// Axis along which the two cross-section charts join.
    pub join_axis: usize,
    /// Largest sampled deviation of either transverse frame length from its
    /// rational working length, in millimetres.
    pub max_frame_length_error_mm: f64,
    /// Largest sampled normalized dot product between the frame vectors and
    /// between each frame vector and the edge tangent.
    pub max_frame_angle_error: f64,
    /// Conservative control-net quantization bound for the rational
    /// reparameterization, in millimetres. Zero means the integer net was
    /// reduced exactly without a lossy rescale.
    pub control_quantization_bound_mm: f64,
}

#[derive(Clone)]
struct Station {
    edge: [i128; 4],
    frame_x: [i128; 4],
    frame_y: [i128; 4],
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.max(1)
}

fn lcm(a: i128, b: i128) -> Result<i128, &'static str> {
    a.checked_div(gcd(a, b))
        .and_then(|v| v.checked_mul(b))
        .ok_or("parametric edge-treatment rational scale overflow")
}

fn checked_i64(value: i128) -> Result<i64, &'static str> {
    i64::try_from(value).map_err(|_| "parametric edge-treatment control exceeds i64")
}

fn round_div_nearest(value: i128, divisor: i128) -> Result<i128, &'static str> {
    if divisor <= 0 {
        return Err("homogeneous quantization scale must be positive");
    }
    let magnitude = value.unsigned_abs();
    let half = (divisor / 2) as u128;
    let rounded = magnitude
        .checked_add(half)
        .ok_or("homogeneous quantization overflow")?
        / divisor as u128;
    let rounded = i128::try_from(rounded).map_err(|_| "homogeneous quantization overflow")?;
    Ok(if value < 0 { -rounded } else { rounded })
}

fn quantize_homogeneous_net(
    nets: &[Vec<[i128; 4]>],
    common_gcd: i128,
) -> Result<(QuantizedNetSet, f64), &'static str> {
    if common_gcd <= 0 {
        return Err("composed edge-treatment net has no positive common gauge");
    }
    let max_abs = nets
        .iter()
        .flatten()
        .flatten()
        .map(|&value| (value / common_gcd).unsigned_abs())
        .max()
        .unwrap_or(0);
    // Leave room for exact degree elevation and concatenation downstream,
    // both of which add homogeneous coefficients before reducing the net.
    let limit = (i64::MAX as u128) / 16;
    let scale_u = max_abs.saturating_add(limit - 1) / limit;
    let scale = i128::try_from(scale_u.max(1))
        .map_err(|_| "homogeneous quantization scale exceeds i128")?;

    let mut output = Vec::with_capacity(nets.len());
    let mut max_control_error = 0.0_f64;
    let mut min_relative_weight = 0.0_f64;
    let mut lower = [f64::INFINITY; 3];
    let mut upper = [f64::NEG_INFINITY; 3];
    for net in nets {
        let mut converted = Vec::with_capacity(net.len());
        for h in net {
            let reduced = h.map(|value| value / common_gcd);
            if reduced[3] <= 0 {
                return Err("reparameterized edge-treatment weights must be positive");
            }
            let q: [i64; 4] = reduced
                .map(|value| round_div_nearest(value, scale).and_then(checked_i64))
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "invalid quantized edge-treatment control")?;
            if q[3] <= 0 {
                return Err("homogeneous quantization collapsed a positive weight");
            }
            let exact_weight = reduced[3] as f64;
            let quantized_weight = q[3] as f64 * scale as f64;
            let relative_weight_error = (quantized_weight - exact_weight).abs() / exact_weight;
            min_relative_weight = min_relative_weight.max(relative_weight_error);
            let exact_point: [f64; 3] =
                std::array::from_fn(|axis| reduced[axis] as f64 / exact_weight);
            let quantized_point: [f64; 3] =
                std::array::from_fn(|axis| q[axis] as f64 / q[3] as f64);
            let delta =
                std::array::from_fn::<_, 3, _>(|axis| exact_point[axis] - quantized_point[axis]);
            max_control_error = max_control_error.max(norm(delta));
            for axis in 0..3 {
                lower[axis] = lower[axis].min(exact_point[axis]);
                upper[axis] = upper[axis].max(exact_point[axis]);
            }
            converted.push(q);
        }
        output.push(converted);
    }
    let diameter = norm(std::array::from_fn(|axis| upper[axis] - lower[axis]));
    let weight_error_bound = if min_relative_weight < 1.0 {
        diameter * (2.0 * min_relative_weight / (1.0 - min_relative_weight))
    } else {
        f64::INFINITY
    };
    let bound = max_control_error + weight_error_bound;
    if !bound.is_finite() || bound > 1.0e-3 {
        return Err("homogeneous reparameterization quantization exceeds the 0.001 mm shape bound");
    }
    Ok((output, bound))
}

fn block_index(degrees: [usize; 3], q: [usize; 3]) -> usize {
    (q[0] * (degrees[1] + 1) + q[1]) * (degrees[2] + 1) + q[2]
}

fn binomial(n: usize, k: usize) -> i128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    (0..k).fold(1_i128, |v, i| v * (n - i) as i128 / (i + 1) as i128)
}

fn power_polynomial(bernstein: &[i128]) -> Result<Vec<i128>, &'static str> {
    let p = bernstein.len() - 1;
    let mut power = vec![0_i128; p + 1];
    for (i, &value) in bernstein.iter().enumerate() {
        for (k, coefficient) in power.iter_mut().enumerate().skip(i) {
            let factor = binomial(p, i)
                .checked_mul(binomial(p - i, k - i))
                .ok_or("NURBS edge polynomial coefficient overflow")?;
            let term = value
                .checked_mul(factor)
                .ok_or("NURBS edge polynomial coefficient overflow")?;
            *coefficient = if (k - i) % 2 == 0 {
                coefficient
                    .checked_add(term)
                    .ok_or("NURBS edge polynomial coefficient overflow")?
            } else {
                coefficient
                    .checked_sub(term)
                    .ok_or("NURBS edge polynomial coefficient overflow")?
            };
        }
    }
    while power.len() > 1 && power.last() == Some(&0) {
        power.pop();
    }
    Ok(power)
}

fn polynomial_product(a: &[i128], b: &[i128]) -> Result<Vec<i128>, &'static str> {
    let mut product = vec![0_i128; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            let term = x
                .checked_mul(y)
                .ok_or("NURBS edge polynomial product overflow")?;
            product[i + j] = product[i + j]
                .checked_add(term)
                .ok_or("NURBS edge polynomial product overflow")?;
        }
    }
    while product.len() > 1 && product.last() == Some(&0) {
        product.pop();
    }
    Ok(product)
}

fn polynomial_to_bernstein(
    power: &[i128],
    degree: usize,
    common_denominator: i128,
) -> Result<Vec<i128>, &'static str> {
    let mut controls = vec![0_i128; degree + 1];
    for (i, control) in controls.iter_mut().enumerate() {
        for (k, &coefficient) in power.iter().enumerate().take(i.min(power.len() - 1) + 1) {
            let numerator = coefficient
                .checked_mul(binomial(i, k))
                .and_then(|v| v.checked_mul(common_denominator / binomial(degree, k)))
                .ok_or("NURBS edge Bernstein coefficient overflow")?;
            *control = control
                .checked_add(numerator)
                .ok_or("NURBS edge Bernstein coefficient overflow")?;
        }
    }
    Ok(controls)
}

fn normalize_ruled_section(
    block: &BracketBlock,
    edge: CellEdge,
) -> Result<(BracketBlock, f64), &'static str> {
    let t_axis = edge.varying_axis;
    if t_axis >= 3 || !(1..=3).contains(&block.degrees[t_axis]) {
        return Err("rational ruled-edge normalization supports curve degrees 1 through 3");
    }
    let transverse: Vec<_> = (0..3).filter(|&i| i != t_axis).collect();
    let [first, second] = transverse.as_slice() else {
        unreachable!()
    };
    let point = |t: usize, a: usize, b: usize| -> [i128; 4] {
        let mut q = [0; 3];
        q[t_axis] = t;
        q[*first] = a;
        q[*second] = b;
        block.controls[block_index(block.degrees, q)].map(i128::from)
    };
    // If the section already has one weight curve, it is already in the
    // canonical sweep gauge and no parameter change is needed.
    let common_rows = (0..=block.degrees[t_axis]).all(|t| {
        let w = point(t, 0, 0)[3];
        (0..=1).all(|a| (0..=1).all(|b| point(t, a, b)[3] == w))
    });
    if common_rows {
        return Ok((block.clone(), 0.0));
    }

    // One transverse direction must be a true extrusion. The other may be a
    // rational ruled section with different boundary weight curves. A
    // monotone projective reparameterization turns each ruled segment into
    // the same affine segment without changing its geometric image.
    let mut candidates = Vec::new();
    for (section_axis, extrusion_axis) in [(*first, *second), (*second, *first)] {
        let side_axes = [*first, *second];
        let section_slot = usize::from(section_axis == side_axes[1]);
        let extrusion_slot = usize::from(extrusion_axis == side_axes[1]);
        let mut reference = None::<([i128; 3], i128)>;
        let mut valid = true;
        for t in 0..=block.degrees[t_axis] {
            for s in 0..=1 {
                let mut a0 = [0; 2];
                let mut a1 = [0; 2];
                a0[section_slot] = s;
                a1[section_slot] = s;
                a0[extrusion_slot] = 0;
                a1[extrusion_slot] = 1;
                let low = point(t, a0[0], a0[1]);
                let high = point(t, a1[0], a1[1]);
                if low[3] <= 0 || high[3] != low[3] {
                    valid = false;
                    break;
                }
                let delta: [i128; 3] = std::array::from_fn(|c| high[c] - low[c]);
                if let Some((rdelta, rw)) = reference {
                    if (0..3).any(|c| delta[c] * rw != rdelta[c] * low[3]) {
                        valid = false;
                        break;
                    }
                } else {
                    reference = Some((delta, low[3]));
                }
            }
            if !valid {
                break;
            }
        }
        if valid {
            candidates.push((section_axis, extrusion_axis, reference.unwrap()));
        }
    }
    let [(section_axis, extrusion_axis, (extrusion_delta, extrusion_weight))] =
        candidates.as_slice()
    else {
        return Err("rational section is not a ruled sweep along one constant extrusion frame");
    };
    let section_slot = usize::from(*section_axis == *second);
    let extrusion_slot = usize::from(*extrusion_axis == *second);
    let mut boundary = [Vec::<[i128; 4]>::new(), Vec::<[i128; 4]>::new()];
    for t in 0..=block.degrees[t_axis] {
        for (s, side_boundary) in boundary.iter_mut().enumerate() {
            let mut q = [0; 2];
            q[section_slot] = s;
            q[extrusion_slot] = 0;
            side_boundary.push(point(t, q[0], q[1]));
        }
    }
    let gauge: [i128; 2] = std::array::from_fn(|side| {
        boundary[side]
            .iter()
            .flat_map(|h| h.iter())
            .fold(0_i128, |g, &x| gcd(g, x))
    });
    if gauge.contains(&0) {
        return Err("rational section boundary has an empty homogeneous gauge");
    }
    let reduced: [Vec<[i128; 4]>; 2] = std::array::from_fn(|side| {
        boundary[side]
            .iter()
            .map(|h| h.map(|x| x / gauge[side]))
            .collect()
    });
    let weights = [
        reduced[0].iter().map(|h| h[3]).collect::<Vec<_>>(),
        reduced[1].iter().map(|h| h[3]).collect::<Vec<_>>(),
    ];
    if weights.iter().flatten().any(|&w| w <= 0) {
        return Err("rational section boundary weights must be positive");
    }
    let mut power_nets: [[Vec<i128>; 4]; 2] =
        std::array::from_fn(|_| std::array::from_fn(|_| Vec::new()));
    for side in 0..2 {
        for c in 0..4 {
            power_nets[side][c] =
                power_polynomial(&reduced[side].iter().map(|h| h[c]).collect::<Vec<_>>())?;
        }
    }
    let mut products: [[Vec<i128>; 4]; 2] =
        std::array::from_fn(|_| std::array::from_fn(|_| Vec::new()));
    for c in 0..3 {
        products[0][c] = polynomial_product(&power_nets[0][c], &power_nets[1][3])?;
        products[1][c] = polynomial_product(&power_nets[1][c], &power_nets[0][3])?;
    }
    products[0][3] = polynomial_product(&power_nets[0][3], &power_nets[1][3])?;
    products[1][3] = products[0][3].clone();
    let degree = products
        .iter()
        .flatten()
        .map(|p| p.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    if !(1..=3).contains(&degree) {
        return Err("exact ruled-section reparameterization would exceed cubic edge degree");
    }
    let mut common_denominator = 1_i128;
    for k in 0..=degree {
        common_denominator = common_denominator
            .checked_div(gcd(common_denominator, binomial(degree, k)))
            .and_then(|v| v.checked_mul(binomial(degree, k)))
            .ok_or("ruled-section Bernstein scale overflow")?;
    }
    let bernstein: [[Vec<i128>; 4]; 2] = std::array::from_fn(|side| {
        std::array::from_fn(|c| {
            polynomial_to_bernstein(&products[side][c], degree, common_denominator)
                .expect("validated small-degree polynomial conversion")
        })
    });
    // Reduce the homogeneous extrusion displacement independently from the
    // two boundary-curve gauges. This avoids multiplying a large input gauge
    // into every polynomial coefficient.
    let shift_gcd = extrusion_delta.iter().copied().fold(*extrusion_weight, gcd);
    let shift_weight = *extrusion_weight / shift_gcd;
    let delta: [i128; 3] = extrusion_delta.map(|x| x / shift_gcd);
    if shift_weight <= 0 {
        return Err("ruled-section extrusion weight must be positive");
    }
    // The candidate search above has already compared the physical extrusion
    // vector at every longitudinal control station and on both section rails.
    // `delta / wref` is that vector in the reduced gauge of boundary zero.
    let mut degrees = [1; 3];
    degrees[t_axis] = degree;
    let mut wide = Vec::with_capacity((degree + 1) * 4);
    for (t, &common_w) in bernstein[0][3].iter().enumerate() {
        for (s, side_net) in bernstein.iter().enumerate() {
            for e in 0..=1 {
                let mut h = [0_i128; 4];
                for c in 0..3 {
                    h[c] = side_net[c][t]
                        .checked_mul(shift_weight)
                        .and_then(|v| {
                            if e == 0 {
                                Some(v)
                            } else {
                                delta[c]
                                    .checked_mul(common_w)
                                    .and_then(|d| v.checked_add(d))
                            }
                        })
                        .ok_or("ruled-section control exceeds i128")?;
                }
                h[3] = common_w
                    .checked_mul(shift_weight)
                    .ok_or("ruled-section weight exceeds i128")?;
                wide.push((t, s, e, h));
            }
        }
    }
    let common_gcd = wide
        .iter()
        .flat_map(|(_, _, _, h)| h.iter())
        .fold(0_i128, |g, &v| gcd(g, v));
    let mut wide_net = vec![Vec::with_capacity((degree + 1) * 4)];
    for (_, _, _, h) in wide.iter() {
        wide_net[0].push(*h);
    }
    let (quantized, control_quantization_bound_mm) =
        quantize_homogeneous_net(&wide_net, common_gcd)?;
    let mut controls = vec![[0_i64; 4]; degrees.iter().map(|p| p + 1).product()];
    for ((t, s, e, _), h) in wide.into_iter().zip(quantized.into_iter().flatten()) {
        let mut q = [0; 3];
        q[t_axis] = t;
        q[*section_axis] = s;
        q[*extrusion_axis] = e;
        controls[block_index(degrees, q)] = h;
    }
    Ok((
        BracketBlock {
            id: block.id.clone(),
            degrees,
            controls,
        },
        control_quantization_bound_mm,
    ))
}

fn tensor_edge(
    block: &BracketBlock,
    edge: CellEdge,
) -> Result<(usize, [usize; 2], Vec<Station>), &'static str> {
    let axis = edge.varying_axis;
    if axis >= 3
        || edge.fixed_sides[axis].is_some()
        || (0..3).any(|i| i != axis && edge.fixed_sides[i].is_none())
    {
        return Err("selected NURBS edge must specify two fixed sides and one varying axis");
    }
    if !(1..=3).contains(&block.degrees[axis])
        || (0..3).any(|i| i != axis && block.degrees[i] != 1)
        || block.controls.len() != block.degrees.iter().map(|p| p + 1).product::<usize>()
    {
        return Err("parametric edge treatment requires a degree-1..3 boundary curve and two linear section axes");
    }
    let transverse: Vec<_> = (0..3).filter(|&i| i != axis).collect();
    let [a, b] = transverse.as_slice() else {
        unreachable!()
    };
    let side_a = usize::from(edge.fixed_sides[*a].unwrap());
    let side_b = usize::from(edge.fixed_sides[*b].unwrap());
    let at = |t: usize, ia: usize, ib: usize| {
        let mut q = [0; 3];
        q[axis] = t;
        q[*a] = ia;
        q[*b] = ib;
        block.controls[block_index(block.degrees, q)].map(i128::from)
    };
    let mut stations = Vec::with_capacity(block.degrees[axis] + 1);
    for t in 0..=block.degrees[axis] {
        let c = at(t, side_a, side_b);
        let xa = at(t, 1 - side_a, side_b);
        let yb = at(t, side_a, 1 - side_b);
        let xy = at(t, 1 - side_a, 1 - side_b);
        if c[3] <= 0 || [xa[3], yb[3], xy[3]].into_iter().any(|w| w != c[3]) {
            return Err(
                "parametric edge treatment requires one common positive weight per section row",
            );
        }
        if (0..4).any(|k| c[k] + xy[k] != xa[k] + yb[k]) {
            return Err("parametric edge treatment requires affine parallelogram sections");
        }
        let frame_x = std::array::from_fn(|k| c[k] - xa[k]);
        let frame_y = std::array::from_fn(|k| c[k] - yb[k]);
        stations.push(Station {
            edge: c,
            frame_x,
            frame_y,
        });
    }
    Ok((axis, [*a, *b], stations))
}

fn bernstein(values: &[f64], t: f64) -> f64 {
    let p = values.len() - 1;
    let mut work = values.to_vec();
    for level in (1..=p).rev() {
        for i in 0..level {
            work[i] = (1.0 - t) * work[i] + t * work[i + 1];
        }
    }
    work[0]
}

fn curve_derivative(net: &[[i128; 4]], t: f64) -> Result<[f64; 3], &'static str> {
    let p = net.len() - 1;
    if p == 0 {
        return Err("parametric edge curve has zero degree");
    }
    let mut out = [0.0; 3];
    let wnet: Vec<_> = net.iter().map(|h| h[3] as f64).collect();
    let w = bernstein(&wnet, t);
    let dw = bernstein(
        &(0..p)
            .map(|i| (p as f64) * (wnet[i + 1] - wnet[i]))
            .collect::<Vec<_>>(),
        t,
    );
    for axis in 0..3 {
        let net_axis: Vec<_> = net.iter().map(|h| h[axis] as f64).collect();
        let x = bernstein(&net_axis, t);
        let dx = bernstein(
            &(0..p)
                .map(|i| (p as f64) * (net_axis[i + 1] - net_axis[i]))
                .collect::<Vec<_>>(),
            t,
        );
        out[axis] = (dx * w - x * dw) / (w * w);
    }
    if out.iter().all(|x| x.is_finite()) {
        Ok(out)
    } else {
        Err("parametric edge curve derivative is nonfinite")
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn rational_length(vector: [i128; 3], weight: i128) -> Result<RationalLength, &'static str> {
    if weight <= 0 {
        return Err("parametric edge frame has a nonpositive edge weight");
    }
    // Normalize every metric length to the same micrometre rational grid.
    // Even an exactly rational source length can have a huge homogeneous
    // denominator after projective normalization; carrying it into the local
    // template LCM would overflow before the final control-net quantization.
    // The rounded length differs from the measured value by at most 0.5 nm.
    let xyz = vector.map(|x| x as f64 / weight as f64);
    let approx = norm([xyz[0], xyz[1], xyz[2]]);
    if !approx.is_finite() || approx <= 0.0 {
        return Err("parametric edge frame has a collapsed transverse direction");
    }
    let den = 1_000_000_i128;
    let num = (approx * den as f64).round() as i128;
    let g = gcd(num, den);
    Ok(RationalLength {
        numerator: i64::try_from(num / g).map_err(|_| "frame length numerator exceeds i64")?,
        denominator: i64::try_from(den / g).map_err(|_| "frame length denominator exceeds i64")?,
    })
}

fn audit_frame(
    stations: &[Station],
    length_x: RationalLength,
    length_y: RationalLength,
) -> Result<(f64, f64), &'static str> {
    let nets = [
        stations.iter().map(|s| s.edge).collect::<Vec<_>>(),
        stations.iter().map(|s| s.frame_x).collect::<Vec<_>>(),
        stations.iter().map(|s| s.frame_y).collect::<Vec<_>>(),
    ];
    let lx = length_x.numerator as f64 / length_x.denominator as f64;
    let ly = length_y.numerator as f64 / length_y.denominator as f64;
    let (mut max_length_error, mut max_angle_error) = (0.0_f64, 0.0_f64);
    for sample in 0..=FRAME_SAMPLES {
        let t = sample as f64 / FRAME_SAMPLES as f64;
        let a = vector_value(&nets[1], &nets[0], t)?;
        let b = vector_value(&nets[2], &nets[0], t)?;
        let tangent = curve_derivative(&nets[0], t)?;
        let (na, nb, nt) = (norm(a), norm(b), norm(tangent));
        if na <= 0.0 || nb <= 0.0 || nt <= 0.0 {
            return Err("parametric edge treatment has a collapsed frame or tangent");
        }
        max_length_error = max_length_error.max((na - lx).abs()).max((nb - ly).abs());
        max_angle_error = max_angle_error
            .max((dot(a, b) / (na * nb)).abs())
            .max((dot(tangent, a) / (nt * na)).abs())
            .max((dot(tangent, b) / (nt * nb)).abs());
    }
    Ok((max_length_error, max_angle_error))
}

fn vector_value(
    vector_net: &[[i128; 4]],
    weight_net: &[[i128; 4]],
    t: f64,
) -> Result<[f64; 3], &'static str> {
    let w = bernstein(
        &weight_net.iter().map(|h| h[3] as f64).collect::<Vec<_>>(),
        t,
    );
    if !w.is_finite() || w <= 0.0 {
        return Err("parametric edge-treatment frame has a nonpositive weight");
    }
    Ok(std::array::from_fn(|axis| {
        bernstein(
            &vector_net
                .iter()
                .map(|h| h[axis] as f64)
                .collect::<Vec<_>>(),
            t,
        ) / w
    }))
}

#[derive(Clone, Copy)]
struct Fraction {
    numerator: i128,
    denominator: i128,
}

impl Fraction {
    fn new(mut numerator: i128, mut denominator: i128) -> Result<Self, &'static str> {
        if denominator == 0 {
            return Err("parametric edge treatment produced a zero rational denominator");
        }
        if denominator < 0 {
            numerator = numerator
                .checked_neg()
                .ok_or("parametric edge treatment fraction overflow")?;
            denominator = denominator
                .checked_neg()
                .ok_or("parametric edge treatment fraction overflow")?;
        }
        let common = gcd(numerator, denominator);
        Ok(Self {
            numerator: numerator / common,
            denominator: denominator / common,
        })
    }

    fn add(self, other: Self) -> Result<Self, &'static str> {
        let common = lcm(self.denominator, other.denominator)?;
        let left = self
            .numerator
            .checked_mul(common / self.denominator)
            .ok_or("parametric edge treatment fraction overflow")?;
        let right = other
            .numerator
            .checked_mul(common / other.denominator)
            .ok_or("parametric edge treatment fraction overflow")?;
        Self::new(
            left.checked_add(right)
                .ok_or("parametric edge treatment fraction overflow")?,
            common,
        )
    }

    fn sub(self, other: Self) -> Result<Self, &'static str> {
        self.add(Self::new(
            other
                .numerator
                .checked_neg()
                .ok_or("parametric edge treatment fraction overflow")?,
            other.denominator,
        )?)
    }

    fn mul(self, other: Self) -> Result<Self, &'static str> {
        Self::new(
            self.numerator
                .checked_mul(other.numerator)
                .ok_or("parametric edge treatment fraction overflow")?,
            self.denominator
                .checked_mul(other.denominator)
                .ok_or("parametric edge treatment fraction overflow")?,
        )
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[derive(Clone, Copy)]
struct RationalCircle {
    center_numerator: [i128; 3],
    radius_numerator: i128,
    denominator: i128,
    fit_error_mm: f64,
}

fn fit_rational_circle(edge: &[[i128; 4]]) -> Result<RationalCircle, &'static str> {
    let points = [
        vector_value(edge, edge, 0.0)?,
        vector_value(edge, edge, 0.5)?,
        vector_value(edge, edge, 1.0)?,
    ];
    let a = std::array::from_fn(|i| points[1][i] - points[0][i]);
    let b = std::array::from_fn(|i| points[2][i] - points[0][i]);
    let normal = cross(a, b);
    let normal2 = dot(normal, normal);
    if normal2 <= 1.0e-24 {
        return Err("variable-frame edge is not a nondegenerate circular arc");
    }
    let center_offset_a = cross(b, normal);
    let center_offset_b = cross(normal, a);
    let a2 = dot(a, a);
    let b2 = dot(b, b);
    let center: [f64; 3] = std::array::from_fn(|i| {
        points[0][i] + (a2 * center_offset_a[i] + b2 * center_offset_b[i]) / (2.0 * normal2)
    });
    let radius = norm(std::array::from_fn(|i| points[0][i] - center[i]));
    if !radius.is_finite() || radius <= 0.0 {
        return Err("variable-frame edge has an invalid fitted circle");
    }
    let denominator = 1_000_000_i128;
    let center_numerator = center.map(|v| (v * denominator as f64).round() as i128);
    let radius_numerator = (radius * denominator as f64).round() as i128;
    if radius_numerator <= 0 {
        return Err("variable-frame circular radius is below rational resolution");
    }
    let rational_center: [f64; 3] = center_numerator.map(|v| v as f64 / denominator as f64);
    let rational_radius = radius_numerator as f64 / denominator as f64;
    let mut fit_error_mm = 0.0_f64;
    for sample in 0..=256 {
        let t = sample as f64 / 256.0;
        let point = vector_value(edge, edge, t)?;
        fit_error_mm = fit_error_mm.max(
            (norm(std::array::from_fn(|i| point[i] - rational_center[i])) - rational_radius).abs(),
        );
    }
    if fit_error_mm > 1.0e-3 {
        return Err("variable edge frame is not circular within the 0.001 mm tolerance");
    }
    Ok(RationalCircle {
        center_numerator,
        radius_numerator,
        denominator,
        fit_error_mm,
    })
}

fn rational_circle_normal_control(
    edge: [i128; 4],
    circle: RationalCircle,
    direction: i128,
) -> Result<[i128; 3], &'static str> {
    let mut out = [0_i128; 3];
    for axis in 0..3 {
        out[axis] = circle
            .denominator
            .checked_mul(edge[axis])
            .and_then(|v| {
                circle.center_numerator[axis]
                    .checked_mul(edge[3])
                    .and_then(|c| v.checked_sub(c))
            })
            .and_then(|v| v.checked_mul(direction))
            .ok_or("rational circular normal control overflow")?;
    }
    Ok(out)
}

fn gcd_controls(blocks: &[BracketBlock]) -> i128 {
    blocks
        .iter()
        .flat_map(|b| b.controls.iter().flatten())
        .fold(0_i128, |g, &x| gcd(g, i128::from(x)))
}

fn scaled_treatment(
    treatment: EdgeTreatment,
    unit_scale: i128,
) -> Result<EdgeTreatment, &'static str> {
    let scale_size = |n: i128, d: i128| -> Result<RationalLength, &'static str> {
        let numerator = n
            .checked_mul(unit_scale)
            .ok_or("parametric edge treatment size overflow")?;
        Ok(RationalLength {
            numerator: i64::try_from(numerator).map_err(|_| "scaled treatment exceeds i64")?,
            denominator: i64::try_from(d).map_err(|_| "treatment denominator exceeds i64")?,
        })
    };
    match treatment {
        EdgeTreatment::Fillet { radius } => Ok(EdgeTreatment::Fillet {
            radius: scale_size(i128::from(radius.numerator), i128::from(radius.denominator))?,
        }),
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => Ok(EdgeTreatment::Chamfer {
            setback_x: scale_size(
                i128::from(setback_x.numerator),
                i128::from(setback_x.denominator),
            )?,
            setback_y: scale_size(
                i128::from(setback_y.numerator),
                i128::from(setback_y.denominator),
            )?,
        }),
    }
}

fn treatment_setbacks(treatment: EdgeTreatment) -> ((i128, i128), (i128, i128)) {
    match treatment {
        EdgeTreatment::Fillet { radius } => (
            (i128::from(radius.numerator), i128::from(radius.denominator)),
            (i128::from(radius.numerator), i128::from(radius.denominator)),
        ),
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => (
            (
                i128::from(setback_x.numerator),
                i128::from(setback_x.denominator),
            ),
            (
                i128::from(setback_y.numerator),
                i128::from(setback_y.denominator),
            ),
        ),
    }
}

struct CircularFrameTreatment<'a> {
    block: &'a BracketBlock,
    curve_axis: usize,
    transverse: [usize; 2],
    stations: &'a [Station],
    treatment: EdgeTreatment,
    length_x: RationalLength,
    length_y: RationalLength,
    max_frame_length_error_mm: f64,
    normalization_bound_mm: f64,
}

fn treat_circular_variable_frame(
    input: CircularFrameTreatment<'_>,
) -> Result<ParametricEdgeTreatment, &'static str> {
    let CircularFrameTreatment {
        block,
        curve_axis,
        transverse,
        stations,
        treatment,
        length_x,
        length_y,
        max_frame_length_error_mm,
        normalization_bound_mm,
    } = input;
    let edge_net: Vec<_> = stations.iter().map(|s| s.edge).collect();
    let circle = fit_rational_circle(&edge_net)?;
    let first_a = vector_value(
        &stations.iter().map(|s| s.frame_x).collect::<Vec<_>>(),
        &edge_net,
        0.0,
    )?;
    let first_point = vector_value(&edge_net, &edge_net, 0.0)?;
    let radial = std::array::from_fn(|axis| {
        first_point[axis] - circle.center_numerator[axis] as f64 / circle.denominator as f64
    });
    let direction = if dot(first_a, radial) >= 0.0 {
        1_i128
    } else {
        -1_i128
    };

    let ly = length_y.numerator as f64 / length_y.denominator as f64;
    let b_net: Vec<_> = stations.iter().map(|s| s.frame_y).collect();
    let a_net: Vec<_> = stations.iter().map(|s| s.frame_x).collect();
    let mut min_x = f64::INFINITY;
    let mut max_x = 0.0_f64;
    let mut max_y_length_error = 0.0_f64;
    let mut max_angle_error = 0.0_f64;
    for sample in 0..=FRAME_SAMPLES {
        let t = sample as f64 / FRAME_SAMPLES as f64;
        let point = vector_value(&edge_net, &edge_net, t)?;
        let x = vector_value(&a_net, &edge_net, t)?;
        let y = vector_value(&b_net, &edge_net, t)?;
        let tangent = curve_derivative(&edge_net, t)?;
        let tangent2 = dot(tangent, tangent);
        if tangent2 <= 0.0 {
            return Err("variable circular edge has a collapsed tangent");
        }
        // A tensor chart may carry a tangential component in its transverse
        // rail. It changes the parameterization of the same ruled face, not
        // the physical cross-section. Remove that component only for the
        // frame classification; the original rail is retained below so the
        // untouched source boundary remains exact.
        let projected_x: [f64; 3] =
            std::array::from_fn(|axis| x[axis] - tangent[axis] * dot(x, tangent) / tangent2);
        let radial: [f64; 3] = std::array::from_fn(|axis| {
            direction as f64
                * (point[axis] - circle.center_numerator[axis] as f64 / circle.denominator as f64)
                / (circle.radius_numerator as f64 / circle.denominator as f64)
        });
        let nx = norm(projected_x);
        let ny = norm(y);
        let nt = norm(tangent);
        if nx <= 0.0 || ny <= 0.0 || nt <= 0.0 {
            return Err("variable circular edge frame has a collapsed direction");
        }
        min_x = min_x.min(nx);
        max_x = max_x.max(nx);
        max_y_length_error = max_y_length_error.max((ny - ly).abs());
        max_angle_error = max_angle_error
            .max((1.0 - (dot(projected_x, radial) / nx).abs()).abs())
            .max((dot(radial, y) / ny).abs())
            .max((dot(radial, tangent) / nt).abs())
            .max((dot(y, tangent) / (ny * nt)).abs());
    }
    if min_x <= 0.0 || max_y_length_error > FRAME_LENGTH_TOLERANCE_MM {
        return Err("variable circular frame requires a noncollapsed radial rail and a constant second frame");
    }
    if max_angle_error > FRAME_ANGLE_TOLERANCE {
        return Err("variable frame is not a circular sweep after removing tangential chart shear");
    }
    let ((setback_x_num, setback_x_den), _) = treatment_setbacks(treatment);
    if min_x <= setback_x_num as f64 / setback_x_den as f64 + 1.0e-3 {
        return Err("edge-treatment setback does not fit throughout the variable radial frame");
    }

    let unit_scale = lcm(
        i128::from(length_x.denominator),
        i128::from(length_y.denominator),
    )?;
    let lx_scaled = i128::from(length_x.numerator)
        .checked_mul(unit_scale / i128::from(length_x.denominator))
        .ok_or("parametric edge frame scale overflow")?;
    let ly_scaled = i128::from(length_y.numerator)
        .checked_mul(unit_scale / i128::from(length_y.denominator))
        .ok_or("parametric edge frame scale overflow")?;
    let lx_scaled_i64 =
        i64::try_from(lx_scaled).map_err(|_| "variable radial frame scale exceeds i64")?;
    let ly_scaled_i64 =
        i64::try_from(ly_scaled).map_err(|_| "variable axial frame scale exceeds i64")?;
    let local = treat_orthogonal_prism_corner_with_contact_rail(
        [[0, lx_scaled_i64], [0, ly_scaled_i64], [0, 10]],
        scaled_treatment(treatment, unit_scale)?,
    )?;
    let radius_numerator = circle.radius_numerator;
    let ((sx_num, sx_den), _) = treatment_setbacks(treatment);
    let contact_numerator = lx_scaled
        .checked_mul(sx_den)
        .and_then(|v| v.checked_sub(sx_num.checked_mul(unit_scale)?))
        .ok_or("variable frame contact coordinate overflow")?;
    if contact_numerator <= 0 {
        return Err("edge-treatment setback consumes the radial frame");
    }

    // A homogeneous control net has one projective gauge per complete net,
    // not one gauge per control point.  Compute a common denominator for the
    // exact profile maps across both output spans before composing them with
    // the source curve.  Using a different denominator at each control point
    // changes the represented rational surface.
    let mut profile_maps = Vec::with_capacity(local.blocks.len());
    let mut profile_scale = 1_i128;
    for template in &local.blocks {
        let mut maps = Vec::with_capacity((template.degrees[0] + 1) * (template.degrees[1] + 1));
        for local_i in 0..=template.degrees[0] {
            for local_j in 0..=template.degrees[1] {
                let local_index = (local_i * (template.degrees[1] + 1) + local_j) * 2;
                let h_local = template.controls[local_index].map(i128::from);
                let h_local_other = template.controls[local_index + 1];
                if h_local[0] != i128::from(h_local_other[0])
                    || h_local[1] != i128::from(h_local_other[1])
                    || h_local[3] != i128::from(h_local_other[3])
                {
                    return Err("local edge-treatment profile is not a tensor sweep");
                }
                let w_local = h_local[3];
                if w_local <= 0 {
                    return Err("local edge-treatment profile has a nonpositive weight");
                }
                let near = h_local[0]
                    .checked_mul(sx_den)
                    .ok_or("variable frame profile comparison overflow")?
                    >= contact_numerator
                        .checked_mul(w_local)
                        .ok_or("variable frame profile comparison overflow")?;
                let (alpha, beta) = if near {
                    (
                        Fraction::new(1, 1)?,
                        Fraction::new(
                            lx_scaled
                                .checked_mul(w_local)
                                .and_then(|v| v.checked_sub(h_local[0]))
                                .and_then(|v| v.checked_neg())
                                .ok_or("variable frame profile offset overflow")?,
                            w_local
                                .checked_mul(unit_scale)
                                .ok_or("variable frame profile offset overflow")?,
                        )?,
                    )
                } else {
                    let alpha = Fraction::new(
                        h_local[0]
                            .checked_mul(sx_den)
                            .ok_or("variable frame profile scale overflow")?,
                        w_local
                            .checked_mul(contact_numerator)
                            .ok_or("variable frame profile scale overflow")?,
                    )?;
                    let setback = Fraction::new(sx_num, sx_den)?;
                    (
                        alpha,
                        alpha.mul(Fraction::new(-setback.numerator, setback.denominator)?)?,
                    )
                };
                let gamma = Fraction::new(
                    h_local[1],
                    w_local
                        .checked_mul(ly_scaled)
                        .ok_or("variable frame second-axis scale overflow")?,
                )?;
                let alpha_delta = alpha.sub(Fraction::new(1, 1)?)?;
                let gamma_delta = gamma.sub(Fraction::new(1, 1)?)?;
                profile_scale = lcm(profile_scale, alpha_delta.denominator)?;
                profile_scale = lcm(profile_scale, beta.denominator)?;
                profile_scale = lcm(profile_scale, gamma_delta.denominator)?;
                maps.push((alpha_delta, beta, gamma_delta));
            }
        }
        profile_maps.push(maps);
    }

    let mut output = Vec::with_capacity(2);
    let mut wide_output = Vec::<Vec<[i128; 4]>>::with_capacity(2);
    for (slot, template) in local.blocks.into_iter().enumerate() {
        let mut degrees = [1; 3];
        degrees[transverse[0]] = template.degrees[0];
        degrees[transverse[1]] = template.degrees[1];
        degrees[curve_axis] = block.degrees[curve_axis];
        let mut net = Vec::with_capacity(degrees.iter().map(|p| p + 1).product());
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    let q = [i, j, k];
                    let local_i = q[transverse[0]];
                    let local_j = q[transverse[1]];
                    let local_index = (local_i * (template.degrees[1] + 1) + local_j) * 2;
                    let h_local = template.controls[local_index].map(i128::from);
                    let h_local_other = template.controls[local_index + 1];
                    if h_local[0] != i128::from(h_local_other[0])
                        || h_local[1] != i128::from(h_local_other[1])
                        || h_local[3] != i128::from(h_local_other[3])
                    {
                        return Err("local edge-treatment profile is not a tensor sweep");
                    }
                    let w_local = h_local[3];
                    let (alpha_delta, beta, gamma_delta) =
                        profile_maps[slot][local_i * (template.degrees[1] + 1) + local_j];
                    let ca = alpha_delta
                        .numerator
                        .checked_mul(profile_scale / alpha_delta.denominator)
                        .ok_or("variable frame profile coefficient overflow")?;
                    let cb = beta
                        .numerator
                        .checked_mul(profile_scale / beta.denominator)
                        .ok_or("variable frame profile coefficient overflow")?;
                    let cg = gamma_delta
                        .numerator
                        .checked_mul(profile_scale / gamma_delta.denominator)
                        .ok_or("variable frame profile coefficient overflow")?;
                    let t = q[curve_axis];
                    let station = &stations[t];
                    let normal = rational_circle_normal_control(station.edge, circle, direction)?;
                    let mut h = [0_i128; 4];
                    for axis in 0..3 {
                        let c = station.edge[axis]
                            .checked_mul(radius_numerator)
                            .and_then(|v| v.checked_mul(profile_scale))
                            .ok_or("variable frame control overflow")?;
                        let a = station.frame_x[axis]
                            .checked_mul(radius_numerator)
                            .and_then(|v| v.checked_mul(ca))
                            .ok_or("variable frame control overflow")?;
                        let b = station.frame_y[axis]
                            .checked_mul(radius_numerator)
                            .and_then(|v| v.checked_mul(cg))
                            .ok_or("variable frame control overflow")?;
                        let n = normal[axis]
                            .checked_mul(cb)
                            .ok_or("variable frame control overflow")?;
                        h[axis] = c
                            .checked_add(a)
                            .and_then(|v| v.checked_add(b))
                            .and_then(|v| v.checked_add(n))
                            .and_then(|v| v.checked_mul(w_local))
                            .ok_or("variable frame control overflow")?;
                    }
                    h[3] = radius_numerator
                        .checked_mul(station.edge[3])
                        .and_then(|v| v.checked_mul(profile_scale))
                        .and_then(|v| v.checked_mul(w_local))
                        .ok_or("variable frame weight overflow")?;
                    if h[3] <= 0 {
                        return Err("variable frame treatment produced a nonpositive weight");
                    }
                    net.push(h);
                }
            }
        }
        output.push(BracketBlock {
            id: format!("{}:span{slot}", block.id),
            degrees,
            controls: Vec::new(),
        });
        wide_output.push(net);
    }
    let common_gcd = wide_output
        .iter()
        .flatten()
        .flatten()
        .fold(0_i128, |g, &value| gcd(g, value));
    let (nets, output_quantization_bound_mm) = quantize_homogeneous_net(&wide_output, common_gcd)?;
    for (span, controls) in output.iter_mut().zip(nets) {
        span.controls = controls.into_iter().collect::<Vec<[i64; 4]>>();
    }
    Ok(ParametricEdgeTreatment {
        spans: output,
        join_axis: transverse[0],
        max_frame_length_error_mm,
        max_frame_angle_error: max_angle_error,
        control_quantization_bound_mm: normalization_bound_mm
            + output_quantization_bound_mm
            + circle.fit_error_mm,
    })
}

/// Apply one exact rational fillet or chamfer to an orthogonal NURBS sweep
/// edge, preserving the source curve degree and parent identity.
///
/// The input must be one tensor Bezier span with a degree-1..3 selected edge,
/// two linear transverse axes, a common weight across each section row, and
/// an orthogonal frame whose sampled length variation is at most 0.001 mm.
/// The output contains two Bezier spans that join along `join_axis`; the
/// caller assembles them under the original design-volume ID.
pub fn treat_nurbs_sweep_edge(
    block: &BracketBlock,
    edge: CellEdge,
    treatment: EdgeTreatment,
) -> Result<ParametricEdgeTreatment, &'static str> {
    let (normalized, control_quantization_bound_mm) = normalize_ruled_section(block, edge)?;
    let (curve_axis, transverse, stations) = tensor_edge(&normalized, edge)?;
    let first = &stations[0];
    let lx = rational_length(
        [first.frame_x[0], first.frame_x[1], first.frame_x[2]],
        first.edge[3],
    )?;
    let ly = rational_length(
        [first.frame_y[0], first.frame_y[1], first.frame_y[2]],
        first.edge[3],
    )?;
    let (max_frame_length_error_mm, max_frame_angle_error) = audit_frame(&stations, lx, ly)?;
    if max_frame_length_error_mm > FRAME_LENGTH_TOLERANCE_MM
        || max_frame_angle_error > FRAME_ANGLE_TOLERANCE
    {
        return treat_circular_variable_frame(CircularFrameTreatment {
            block: &normalized,
            curve_axis,
            transverse,
            stations: &stations,
            treatment,
            length_x: lx,
            length_y: ly,
            max_frame_length_error_mm,
            normalization_bound_mm: control_quantization_bound_mm,
        });
    }

    let unit_scale = lcm(i128::from(lx.denominator), i128::from(ly.denominator))?;
    let (num_a, den_a, num_b, den_b) = match treatment {
        EdgeTreatment::Fillet { radius } => (
            i128::from(radius.numerator),
            i128::from(radius.denominator),
            i128::from(radius.numerator),
            i128::from(radius.denominator),
        ),
        EdgeTreatment::Chamfer {
            setback_x,
            setback_y,
        } => (
            i128::from(setback_x.numerator),
            i128::from(setback_x.denominator),
            i128::from(setback_y.numerator),
            i128::from(setback_y.denominator),
        ),
    };
    let lx_scaled = i128::from(lx.numerator)
        .checked_mul(unit_scale / i128::from(lx.denominator))
        .ok_or("parametric edge frame scale overflow")?;
    let ly_scaled = i128::from(ly.numerator)
        .checked_mul(unit_scale / i128::from(ly.denominator))
        .ok_or("parametric edge frame scale overflow")?;
    let lx_scaled = i64::try_from(lx_scaled).map_err(|_| "parametric edge frame exceeds i64")?;
    let ly_scaled = i64::try_from(ly_scaled).map_err(|_| "parametric edge frame exceeds i64")?;
    let scale_size = |n: i128, d: i128| -> Result<RationalLength, &'static str> {
        let numerator = n
            .checked_mul(unit_scale)
            .ok_or("parametric edge treatment size overflow")?;
        Ok(RationalLength {
            numerator: i64::try_from(numerator).map_err(|_| "scaled treatment exceeds i64")?,
            denominator: i64::try_from(d).map_err(|_| "treatment denominator exceeds i64")?,
        })
    };
    let scaled_treatment = match treatment {
        EdgeTreatment::Fillet { .. } => EdgeTreatment::Fillet {
            radius: scale_size(num_a, den_a)?,
        },
        EdgeTreatment::Chamfer { .. } => EdgeTreatment::Chamfer {
            setback_x: scale_size(num_a, den_a)?,
            setback_y: scale_size(num_b, den_b)?,
        },
    };
    let mut local = treat_orthogonal_prism_corner_with_contact_rail(
        [[0, lx_scaled], [0, ly_scaled], [0, 10]],
        scaled_treatment,
    )?;
    // Homogeneous controls have a free common gauge. Reduce the template
    // before composing it with source weights to keep the integer net small.
    let local_gcd = gcd_controls(&local.blocks);
    if local_gcd > 1 {
        for block in &mut local.blocks {
            for h in &mut block.controls {
                for value in h {
                    *value = i64::try_from(i128::from(*value) / local_gcd)
                        .map_err(|_| "normalized local template exceeds i64")?;
                }
            }
        }
    }
    let common = lcm(i128::from(lx_scaled), i128::from(ly_scaled))?;
    let cx = common / i128::from(lx_scaled);
    let cy = common / i128::from(ly_scaled);
    let [axis_x, axis_y] = transverse;
    let degree_curve = normalized.degrees[curve_axis];
    let mut output = Vec::with_capacity(2);
    let mut wide_output = Vec::<Vec<[i128; 4]>>::with_capacity(2);
    for (slot, template) in local.blocks.into_iter().enumerate() {
        let mut degrees = [1; 3];
        degrees[axis_x] = template.degrees[0];
        degrees[axis_y] = template.degrees[1];
        degrees[curve_axis] = degree_curve;
        let mut controls = Vec::<[i128; 4]>::with_capacity(degrees.iter().map(|p| p + 1).product());
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    let q = [i, j, k];
                    let template_i = q[axis_x];
                    let template_j = q[axis_y];
                    let template_index = (template_i * (template.degrees[1] + 1) + template_j) * 2;
                    let local_h = template.controls[template_index].map(i128::from);
                    let local_other = template.controls[template_index + 1];
                    if local_h[0] != i128::from(local_other[0])
                        || local_h[1] != i128::from(local_other[1])
                        || local_h[3] != i128::from(local_other[3])
                    {
                        return Err("local edge-treatment profile is not a tensor sweep");
                    }
                    let station = &stations[q[curve_axis]];
                    let diagonal: [i128; 4] = std::array::from_fn(|c| {
                        station.edge[c] - station.frame_x[c] - station.frame_y[c]
                    });
                    let mut h = [0_i128; 4];
                    for c in 0..3 {
                        h[c] = diagonal[c]
                            .checked_mul(local_h[3])
                            .and_then(|v| v.checked_mul(common))
                            .and_then(|v| {
                                station.frame_x[c]
                                    .checked_mul(local_h[0])
                                    .and_then(|a| a.checked_mul(cx))
                                    .and_then(|a| v.checked_add(a))
                            })
                            .and_then(|v| {
                                station.frame_y[c]
                                    .checked_mul(local_h[1])
                                    .and_then(|b| b.checked_mul(cy))
                                    .and_then(|b| v.checked_add(b))
                            })
                            .ok_or("composed edge-treatment control exceeds i128")?;
                    }
                    h[3] = station.edge[3]
                        .checked_mul(local_h[3])
                        .and_then(|v| v.checked_mul(common))
                        .ok_or("composed edge-treatment weight exceeds i128")?;
                    if h[3] <= 0 {
                        return Err("composed edge-treatment weight must be positive");
                    }
                    controls.push(h);
                }
            }
        }
        output.push(BracketBlock {
            id: format!("{}:span{slot}", normalized.id),
            degrees,
            controls: Vec::new(),
        });
        wide_output.push(controls);
    }
    let common_gcd = wide_output
        .iter()
        .flatten()
        .flatten()
        .fold(0_i128, |g, &v| gcd(g, v));
    if common_gcd == 0 {
        return Err("composed edge-treatment net is empty");
    }
    for (block, controls) in output.iter_mut().zip(wide_output) {
        block.controls = controls
            .into_iter()
            .map(|h| {
                h.map(|v| checked_i64(v / common_gcd))
                    .into_iter()
                    .collect::<Result<Vec<_>, _>>()?
                    .try_into()
                    .map_err(|_| "invalid composed edge-treatment control")
            })
            .collect::<Result<Vec<[i64; 4]>, &'static str>>()?;
    }
    Ok(ParametricEdgeTreatment {
        spans: output,
        join_axis: axis_x,
        max_frame_length_error_mm,
        max_frame_angle_error,
        control_quantization_bound_mm,
    })
}
