use super::*;

pub(super) fn support(section: &RegularSection, d: usize) -> [Q; 2] {
    let values = section
        .unit_prism()
        .parents
        .iter()
        .flat_map(|p| p.controls.chunks_exact(2))
        .map(|pair| n(pair[0][d]) / n(pair[0][3]));
    [values.clone().min().unwrap(), values.max().unwrap()]
}

/// A station advances the frame by translating its origin and rotating
/// one axis in its normal plane. Other columns remain parallel.
fn matrix(
    f: &Frame,
    radial: usize,
    cos: &Q,
    sin: &Q,
    weight: &Q,
    displacement: &Point3,
) -> Station {
    from_fn(|k| {
        let (column, i) = (k / 4, k % 4);
        if i == 3 {
            return if column == 2 {
                weight.clone()
            } else {
                Q::zero()
            };
        }
        if column == 2 {
            return &f.origin[i] * weight + &displacement[i];
        }
        if column == radial {
            &f.axes[column][i] * cos - &f.axes[2][i] * sin
        } else {
            &f.axes[column][i] * weight
        }
    })
}

pub(super) fn straight(f: &mut Frame, length: Q) -> Result<Segment> {
    if !length.is_positive() {
        return Err("station length must be positive".into());
    }
    let columns = [Q::zero(), length.clone()].map(|s| {
        matrix(
            f,
            0,
            &Q::one(),
            &Q::zero(),
            &Q::one(),
            &from_fn(|i| &f.axes[2][i] * &s),
        )
    });
    f.origin = from_fn(|i| &f.origin[i] + &f.axes[2][i] * &length);
    Ok(Segment {
        columns: columns.into(),
        speed: [length.clone(), length],
    })
}

/// The centre has transverse coordinate offset. For t in [0,1] the
/// angular velocity is 2/(1+t²), and the transported frame has no spin
/// about the tangent. The signed radius is affine on the section hull.
pub(super) fn bend(
    section: &RegularSection,
    f: &mut Frame,
    d: usize,
    sign: &Q,
    offset: &Q,
) -> Result<Segment> {
    let mut radii = support(section, d).map(|p| sign * (offset - p));
    radii.sort();
    let [lo, hi] = radii;
    if !lo.is_positive() {
        return Err("station bend requires strict radial clearance".into());
    }
    let columns = [[1, 0, 1], [1, 1, 1], [0, 2, 2]].map(|h| {
        let [c, s, w] = h.map(n);
        let s = s * sign;
        let delta = from_fn(|i| offset * ((&w - &c) * &f.axes[d][i] + &s * &f.axes[2][i]));
        matrix(f, d, &c, &s, &w, &delta)
    });
    let e = f.axes[d].clone();
    let z = f.axes[2].clone();
    f.origin = from_fn(|i| &f.origin[i] + offset * (&e[i] + sign * &z[i]));
    f.axes[d] = z.map(|x| -sign * x);
    f.axes[2] = e.map(|x| sign * x);
    Ok(Segment {
        columns: columns.into(),
        speed: [lo, n(2) * hi],
    })
}

/// Maxima of sigma_max² and 1/sigma_min² for the planar columns, in
/// local unit coordinates. The law never changes their singular values.
pub(super) fn sizes(section: &RegularSection) -> Option<[Q; 2]> {
    let mut result = [Q::zero(), Q::zero()];
    for p in &section.unit_prism().parents {
        for cell in p.extract_bezier().ok()? {
            let b = cell.block;
            let [d, e, _] = b.degrees;
            let net = b
                .controls
                .chunks_exact(2)
                .map(|h| [0, 1, 3].map(|i| n(h[0][i])))
                .collect::<Vec<_>>();
            let sizes = section_bound::sizes([d, e], &net).ok()?;
            for (r, value) in result.iter_mut().zip(sizes) {
                *r = value.max(r.clone());
            }
        }
    }
    Some(result)
}

/// Minimize the maximum of the two squared cross ratios exactly. The
/// section ratio is already bounded. Each monotone term refers to a
/// closed span: the swept derivative is orthogonal to the other two.
pub(super) fn partition(s: &Segment, sizes: Option<&[Q; 2]>) -> (usize, bool) {
    partition_at(s, sizes, None)
}

/// Return the natural minimizer, but certify the actual retained count
/// when one is prescribed. Never transfer the optimum's bound to another grid.
pub(super) fn partition_at(
    s: &Segment,
    sizes: Option<&[Q; 2]>,
    retained: Option<usize>,
) -> (usize, bool) {
    // At most 2/3 radians on a quadratic subarc, strictly below pi/4.
    let min = if s.columns.len() == 3 { 3 } else { 1 };
    let Some([m, inv]) = sizes else {
        return (min, false);
    };
    let [v, w] = &s.speed;
    let a = m / v.pow(2);
    let b = inv * w.pow(2);
    let cost = |i: usize| {
        let k = Q::from_integer(i.into()).pow(2);
        (&a * &k).max(&b / k)
    };
    let mut low = min;
    let mut high = spline::MAX_EXTRACTED_CELLS;
    while high > low {
        let mid = (low + high) / 2;
        if cost(mid) <= cost(mid + 1) {
            high = mid
        } else {
            low = mid + 1
        }
    }
    (
        low,
        cost(retained.unwrap_or(low)) <= Q::from_integer(SHARED_MAX_KAPPA.into()).pow(2),
    )
}
