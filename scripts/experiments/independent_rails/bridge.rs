//! Replace the taper width as speed by an affine function of projected
//! position through the two box ends abutting the triangular tips.
use super::*;

fn projection(p: &H, unit: &[Q; 3]) -> Q {
    unit.iter().zip(p).map(|(a, b)| a * b).sum::<Q>() / &p[3]
}

pub(super) fn schedule(
    mesh: &Mesh,
    selected: &[bool],
    x: &[Q; 3],
    y: &[Q; 3],
) -> Result<(pace::Pace, Q)> {
    let mut samples = BTreeMap::new();
    let d = STRIDE[1];
    for (e, &yes) in mesh.elements.iter().zip(selected) {
        if !yes || e.kind != Kind::Hex {
            continue;
        }
        for j in fibres::starts(e, d) {
            let row = [0, 1, 2, 3].map(|i| &mesh.points[j + i * d]);
            let w = fibres::width(row, y).ok_or("bridge_width")?;
            if samples
                .insert(projection(row[0], x), w.clone())
                .is_some_and(|v| v != w)
            {
                return Err("bridge_profile");
            }
        }
    }
    let (a, u) = samples.first_key_value().ok_or("bridge_empty")?;
    let (b, v) = samples.last_key_value().ok_or("bridge_empty")?;
    if a == b {
        return Err("bridge_length");
    }
    let slope = (v - u) / (b - a);
    let mut speeds = Vec::new();
    for e in &mesh.elements {
        let values = std::array::from_fn::<_, 4, _>(|i| {
            if e.kind != Kind::Hex {
                return u.clone();
            }
            let t = projection(&mesh.points[e.first + STRIDE[0] * i], x);
            u + &slope * (t - a)
        });
        if values.iter().any(|z| z <= &Q::zero()) {
            return Err("bridge_speed");
        }
        speeds.push(values);
    }
    let peak = speeds.iter().flatten().max().unwrap().clone();
    for q in speeds.iter_mut().flatten() {
        *q /= &peak;
    }
    Ok((speeds, peak))
}

// C2 through the new internal knot, zero second derivative at the lower
// wall, same speed at both ends. The compact layout only needs C1.
pub(super) fn shape(
    mesh: &mut Mesh,
    selected: &[bool],
    pace: &pace::Pace,
    peak: &Q,
    y: &[Q; 3],
    split: bool,
) -> Result<()> {
    let d = STRIDE[1];
    let mut extra = selected.len();
    for (i, &yes) in selected.iter().enumerate() {
        if !yes {
            continue;
        }
        let e = &mesh.elements[i];
        let high = if split {
            let k = extra;
            extra += 1;
            k
        } else {
            i
        };
        if e.kind != Kind::Hex {
            continue;
        }
        for j in fibres::starts(e, d) {
            let end = mesh.elements[high].first + j - e.first + 3 * d;
            let a = mesh.points[j].clone();
            let b = mesh.points[end].clone();
            if a[3] != b[3] || a[3] <= Q::zero() {
                return Err("bridge_weight");
            }
            let w = projection(&b, y) - projection(&a, y);
            let s = &pace[i][(j - e.first) / STRIDE[0]] * peak;
            let two = Q::from_integer(2.into());
            let h = &s / Q::from_integer(6.into());
            let offsets = if split {
                vec![
                    Q::zero(),
                    h.clone(),
                    &two * &h,
                    (&w + &s) / (&two * &two),
                    &w / &two + &h,
                    &w - &h,
                    w,
                ]
            } else {
                vec![Q::zero(), &two * &h, &w - &two * &h, w]
            };
            if offsets.windows(2).any(|p| p[0] >= p[1]) {
                return Err("bridge_order");
            }
            for (p, t) in offsets.iter().enumerate() {
                let mut value = a.clone();
                for k in 0..3 {
                    value[k] += t * &y[k] * &a[3];
                }
                if p + 1 == offsets.len() && value != b {
                    return Err("bridge_direction");
                }
                if p <= 3 {
                    mesh.points[j + p * d] = value.clone();
                }
                if split && p >= 3 {
                    mesh.points[end - (6 - p) * d] = value;
                }
            }
        }
    }
    Ok(())
}
