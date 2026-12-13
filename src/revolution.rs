//! Sweep the certified XY section about a line parallel to X or Y.
//! The positive sweep leaves the sketch toward +Z on either side of the axis.
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, vector::encode_homogeneous_q},
    incidence::Orientation,
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};
use num_traits::{One, Signed, Zero};

mod axis;
type Result<T> = std::result::Result<T, &'static str>;
fn n(x: i64) -> Q {
    Q::from_integer(x.into())
}

/// Alternating Taylor enclosure on [0,pi/4].
fn trig(x: &Q, sine: bool) -> (Q, Q) {
    let mut term = if sine { x.clone() } else { Q::one() };
    let mut sum = term.clone();
    for j in 1..=11 {
        let k = 2 * j + i64::from(sine);
        term = -term * x * x / n(k * (k - 1));
        sum += &term;
    }
    (sum.clone(), sum - term)
}

fn tangent(deg: u16, r: &Q) -> Result<(Q, Q)> {
    if deg == 90 {
        return Ok((Q::one(), Q::zero()));
    }
    let (a, b) = crate::exact::integration::pi_interval();
    let f = n(deg.into()) / n(360);
    // Round outwards before powering the endpoints in the Taylor sums.
    let grid = n(2).pow(80);
    let x = (a * &f * &grid).floor() / &grid;
    let y = (b * f * &grid).ceil() / grid;
    let lo = trig(&x, true).0 / trig(&x, false).1;
    let hi = trig(&y, true).1 / trig(&y, false).0;
    let tol = crate::tolerance::APPROX;
    let speed = r + r;
    let delta = Q::new(tol.numerator.into(), tol.denominator.into()) / &speed;
    let t = crate::exact::simplest_rational_between(
        &(&hi - &delta).max(&lo / n(2)),
        &(&lo + &delta).min((&hi + n(1)) / n(2)),
    )
    .ok_or("revolution_angle_precision")?;
    let err = (&t - lo).abs().max((&t - hi).abs()) * speed;
    if err > delta * (r + r) {
        return Err("revolution_angle_precision");
    }
    // Report a short rational upper bound in thousandths of the budget.
    let step = Q::new(tol.numerator.into(), tol.denominator.into()) / n(1000);
    Ok((t, (&err / &step).ceil() * step))
}

fn sector(
    p: &NurbsVolume,
    radial: usize,
    offset: &Q,
    side: &Q,
    k: usize,
    t: &Q,
) -> Result<NurbsVolume> {
    let mut out = p.clone();
    out.id = format!("turn/{k}/{}", p.id);
    out.degrees[2] = 2;
    out.shape[2] = 3;
    out.knots[2] = vec![Ratio::zero(); 3];
    out.knots[2].extend([Ratio::one(); 3]);
    let mut net = Vec::new();
    for pair in p.controls.chunks_exact(2) {
        let h = pair[0].map(n);
        let r = &h[radial] - offset * &h[3];
        for (mut c, mut s, w) in [
            (n(1), n(0), n(1)),
            (n(1), t.clone(), n(1)),
            (n(1) - t * t, t + t, n(1) + t * t),
        ] {
            for _ in 0..k {
                (c, s) = (-s, c);
            }
            let mut a = h.clone().map(|x| x * &w);
            a[radial] = offset * &a[3] + &r * c;
            a[2] = side * &r * s;
            net.push(a);
        }
    }
    out.controls = encode_homogeneous_q(&net)?;
    Ok(out)
}

fn section_limits(b: &NurbsBody, radial: usize, offset: &Q) -> Result<(Q, Q)> {
    if !b.embedded_edges.is_empty()
        || b.interfaces
            .iter()
            .any(|i| i.first.axis == 2 || i.second.axis == 2)
    {
        return Err("revolution_requires_one_section");
    }
    let mut side = Q::zero();
    let mut radius = Q::zero();
    for p in &b.parents {
        if p.shape[2] != 2 || p.degrees[2] != 1 {
            return Err("revolution_requires_one_section");
        }
        for pair in p.controls.chunks_exact(2) {
            let [x, y, _, w] = pair[0];
            if w <= 0 || [x, y, w] != [pair[1][0], pair[1][1], pair[1][3]] {
                return Err("revolution_requires_prism");
            }
            let r = n(pair[0][radial]) / n(w) - offset;
            if side.is_zero() {
                side = r.signum();
            }
            if &side * &r < Q::zero() {
                return Err("revolution_axis_clearance");
            }
            radius = radius.max(r.abs());
        }
    }
    if radius.is_zero() {
        return Err("empty_revolution");
    }
    Ok((side, radius))
}

/// A native body plus a certified bound (mm) on the final angular trim.
/// axis=0 sweeps about y=offset, axis=1 about x=offset.
pub fn revolve(recipe: &Json, axis: usize, offset: Q, degrees: u16) -> Result<(NurbsBody, Q)> {
    if axis > 1 || !(1..=360).contains(&degrees) {
        return Err("revolution_axis_or_angle");
    }
    let mut base = crate::section_patches::native_body_rings(recipe)?;
    let radial = 1 - axis;
    let (side, r) = section_limits(&base, radial, &offset)?;
    let strips = axis::prepare(&mut base, axis, &offset, &side)?;
    let count = usize::from(degrees.div_ceil(90));
    let (last, error) = tangent((degrees - 1) % 90 + 1, &r)?;
    let mut body = NurbsBody {
        parents: vec![],
        interfaces: vec![],
        boundary_regions: vec![],
        embedded_edges: vec![],
    };
    for k in 0..count {
        let end = k + 1 == count;
        let t = if end { last.clone() } else { Q::one() };
        let rename = |region: &mut BoundaryRegion| {
            region.parent_id = format!("turn/{k}/{}", region.parent_id)
        };
        for mut i in base.interfaces.clone() {
            rename(&mut i.first);
            rename(&mut i.second);
            body.interfaces.push(i);
        }
        for mut b in base.boundary_regions.clone() {
            if b.region.axis == 2 && (degrees == 360 || if b.region.upper { !end } else { k != 0 })
            {
                continue;
            }
            rename(&mut b.region);
            body.boundary_regions.push(b);
        }
        for p in &base.parents {
            let v = sector(p, radial, &offset, &side, k, &t)?;
            if !end || degrees == 360 {
                let first =
                    BoundaryRegion::whole(&v, 2, true).map_err(|_| "invalid_revolution_side")?;
                let mut second = first.clone();
                second.upper = false;
                second.parent_id = format!("turn/{}/{}", (k + 1) % count, p.id);
                body.interfaces.push(VolumeInterface {
                    first,
                    second,
                    orientation: Orientation {
                        swap: false,
                        flip_first: false,
                        flip_second: false,
                    },
                });
            }
            body.parents.push(v);
        }
    }
    axis::fill(
        &mut body, &base, axis, &offset, &side, degrees, &last, strips,
    )?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok((body, error))
}
