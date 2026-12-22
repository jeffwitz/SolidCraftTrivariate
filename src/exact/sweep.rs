//! Exact closed-cell bounds for straight, mitered and oblique sweeps.
use super::{
    bezier::{self, Q},
    planar::{cross2, dot, Point},
    polynomial as p,
    speed::Net,
};
use num_traits::{One, Zero};

pub(crate) type Result<T> = std::result::Result<T, &'static str>;

/// Inner A=X/W and linear outer B in one degree and weight function. Unit
/// endpoint weights give identical, not only projectively equal, spokes.
pub(crate) fn common(net: &[[Q; 3]], a: &Point, b: &Point) -> Result<[Net; 2]> {
    let x = &net[0][2];
    let y = &net[net.len() - 1][2];
    let inner: Net = if x == y {
        net.iter().map(|h| h.clone().map(|v| v / x)).collect()
    } else {
        bezier::multiply_linear(net, &x.recip(), &y.recip())?
    };
    paired(&inner, a, b)
}

/// The two radial endpoints have a common weight function. For exact
/// projective trace comparisons no unit gauge at the corners is needed.
pub(crate) fn paired(net: &[[Q; 3]], a: &Point, b: &Point) -> Result<[Net; 2]> {
    let inner = bezier::elevate(net, net.len())?;
    let outer = aligned_line(&inner, a, b)?;
    Ok([inner, outer])
}

/// Attach an affine line to the same angular weight polynomial. Requires
/// enough spare degree for the numerator; never rounds a high coefficient.
pub(crate) fn aligned_line(inner: &Net, a: &Point, b: &Point) -> Result<Net> {
    let degree = inner.len() - 1;
    let w = power(inner, 2);
    let numerator =
        |k: usize| p::power_to_bernstein(&p::mul(&w, &vec![a[k].clone(), &b[k] - &a[k]]), degree);
    let (u, v) = (numerator(0)?, numerator(1)?);
    let outer = inner
        .iter()
        .enumerate()
        .map(|(i, h)| [u[i].clone(), v[i].clone(), h[2].clone()])
        .collect();
    Ok(outer)
}

fn power(net: &[[Q; 3]], k: usize) -> p::Polynomial {
    p::bernstein_to_power(&net.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
}

/// R, U, V = radial derivative, angular derivative at radial 0 and 1,
/// respectively, with a common strictly positive denominator W². Original
/// element parameters are retained even on proof subdivisions.
fn columns(a: &Net, b: &Net) -> Result<Vec<[Q; 7]>> {
    let degree = 2 * (a.len() - 1);
    let w = power(a, 2);
    let dw = p::derivative(&w);
    let coeff = |x| p::power_to_bernstein(&x, degree);
    let deriv = |x: &p::Polynomial| coeff(p::sub(&p::mul(&w, &p::derivative(x)), &p::mul(&dw, x)));
    let mut out = vec![std::array::from_fn(|_| Q::zero()); degree + 1];
    for (h, d) in out.iter_mut().zip(coeff(p::mul(&w, &w))?) {
        h[6] = d;
    }
    for k in 0..2 {
        let (x, y) = (power(a, k), power(b, k));
        let r = coeff(p::mul(&w, &p::sub(&y, &x)))?;
        let (u, v) = (deriv(&x)?, deriv(&y)?);
        for (i, h) in out.iter_mut().enumerate() {
            h[k] = r[i].clone();
            h[k + 2] = u[i].clone();
            h[k + 4] = v[i].clone();
        }
    }
    Ok(out)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Proof {
    pub det_lower: Q,
    pub kappa2_squared_upper: Q,
    pub leaves: usize,
}

fn norm2(x: &Point) -> Q {
    dot(x, x)
}

/// The two planar columns lie in conv(R_i) and conv(U_i,V_i). The
/// determinant is bilinear; the squared norm is convex. With planar block
/// M, f=||M||²_F, d=det M and height h, the Frobenius product squared is
/// (f+h²)(h⁻²+f/d²). Compare on the unit cube, not a rescaled proof leaf.
fn planar_bounds(net: &[[Q; 7]]) -> Option<(Vec<Point>, Vec<Point>, Q)> {
    let column = |row: &[Q; 7], k: usize| [&row[k] / &row[6], &row[k + 1] / &row[6]];
    let r: Vec<_> = net.iter().map(|c| column(c, 0)).collect();
    let t: Vec<_> = net
        .iter()
        .flat_map(|c| [column(c, 2), column(c, 4)])
        .collect();
    let d = r
        .iter()
        .flat_map(|a| t.iter().map(move |b| cross2(a, b)))
        .min()?;
    if d <= Q::zero() {
        return None;
    }
    Some((r, t, d))
}

fn frobenius(r: &[Point], t: &[Point]) -> Q {
    r.iter().map(norm2).max().unwrap() + t.iter().map(norm2).max().unwrap()
}

fn straight(f: Q, d: Q, h: &Q, miter: Option<&Q>) -> Proof {
    let h2 = h * h;
    let k = if let Some(longest) = miter {
        // In the local orthonormal frame J = [M 0; s M[0,:] l],
        // |s|<=1, h<=l<=longest. Its inverse has bottom row (-s,0,1)/l.
        let two = Q::one() + Q::one();
        (&two * &f + longest * longest) * (&two / &h2 + &f / (&d * &d))
    } else {
        (&f + &h2) * (Q::one() / &h2 + &f / (&d * &d))
    };
    Proof {
        det_lower: d * h,
        kappa2_squared_upper: k,
        leaves: 1,
    }
}

fn prove(
    net: &[[Q; 7]],
    cap2: &Q,
    depth: usize,
    lift: &impl Fn(&[Point], &[Point], Q) -> Proof,
) -> Option<Proof> {
    if let Some(bound) = planar_bounds(net)
        .map(|(r, t, d)| lift(&r, &t, d))
        .filter(|p| p.kappa2_squared_upper <= *cap2)
    {
        return Some(bound);
    }
    if depth == 0 {
        return None;
    }
    let (left, right) = bezier::split(net, &Q::new(1.into(), 2.into()));
    let a = prove(&left, cap2, depth - 1, lift)?;
    let b = prove(&right, cap2, depth - 1, lift)?;
    Some(Proof {
        det_lower: a.det_lower.min(b.det_lower),
        kappa2_squared_upper: a.kappa2_squared_upper.max(b.kappa2_squared_upper),
        leaves: a.leaves + b.leaves,
    })
}

pub(crate) fn certify(a: &Net, b: &Net, h: &Q, cap: &Q) -> Result<Proof> {
    certify_span(a, b, h, cap, None)
}
pub(crate) fn certify_span(a: &Net, b: &Net, h: &Q, cap: &Q, miter: Option<&Q>) -> Result<Proof> {
    if miter.is_some_and(|v| v < h)
        || h <= &Q::zero()
        || cap < &Q::one()
        || a.len() != b.len()
        || a.len() < 2
        || a.iter()
            .zip(b)
            .any(|(x, y)| x[2] <= Q::zero() || x[2] != y[2])
    {
        return Err("invalid ruled sweep");
    }
    prove(&columns(a, b)?, &(cap * cap), 8, &|r, t, d| {
        let f = frobenius(r, t);
        straight(f, d, h, miter)
    })
    .ok_or("ruled cell orientation or quality not proved")
}

pub(crate) const OBLIQUE_QUALITY: &str = "side exit orientation or quality not proved";

/// The lift ends either at the side or after a constant horizontal
/// travel. For the latter t=Z/(s travel), X=x-travel t. The inverse
/// x=X+Z/s is the same; the forward planar columns have no shear.
pub(crate) fn certify_oblique(
    a: &Net,
    b: &Net,
    s: &Q,
    cap: &Q,
    layers: usize,
    travel: Option<&Q>,
) -> Result<Proof> {
    if layers == 0
        || a.len() < 2
        || a.len() != b.len()
        || s <= &Q::zero()
        || cap < &Q::one()
        || a.iter()
            .zip(b)
            .any(|(p, r)| p[2] <= Q::zero() || p[2] != r[2])
    {
        return Err("invalid side exit lift");
    }
    let n = Q::from_integer(layers.into());
    let x = a
        .iter()
        .chain(b)
        .map(|h| travel.cloned().unwrap_or_else(|| &h[0] / &h[2]));
    let lo = x.clone().min().ok_or("missing strip")? / &n;
    let hi = x.max().ok_or("missing strip")? / &n;
    if lo <= Q::zero() {
        return Err("side exit reaches common edge");
    }
    let s2 = s * s;
    prove(&columns(a, b)?, &(cap * cap), 8, &|r, t, d| {
        let f = frobenius(r, t);
        // Sum squared column lengths for J and squared row lengths for
        // its inverse. Each t-dependent quadratic peaks at an endpoint.
        let direct = (if travel.is_some() {
            Q::one()
        } else {
            Q::one().max(s2.clone())
        }) * &f
            + (Q::one() + &s2) * &hi * &hi;
        let inverse = (Q::one() + s2.recip()) * f / (&d * &d)
            + (if travel.is_some() {
                s2.recip()
            } else {
                Q::one().max(s2.recip())
            }) / (&lo * &lo);
        Proof {
            det_lower: d * s * &lo,
            kappa2_squared_upper: direct * inverse,
            leaves: 1,
        }
    })
    .ok_or(OBLIQUE_QUALITY)
}

/// Multiply a bilinear physical map by a positive bivariate gauge. Match
/// u=1 to the first side, v=1 to the reversed second; both low sides have
/// constant unit gauge. Corner order for the physical map is 00,01,10,11.
pub(crate) fn gauged_quad(corners: &[[Q; 3]; 4], first: &Net, second: &Net) -> Result<Net> {
    use super::tensor_jacobian::TensorBernstein as B;
    if first.len() != second.len() || first.len() < 3 {
        return Err("inconsistent core edge degrees");
    }
    let d = first.len() - 1;
    let weights = |curve: &Net| p::power_to_bernstein(&power(curve, 2), d - 1);
    let a = weights(first)?;
    let b = weights(second)?;
    if [&a[0], &a[d - 1], &b[0], &b[d - 1]]
        .iter()
        .any(|w| !w.is_one())
        || a.iter().chain(&b).any(|w| w <= &Q::zero())
    {
        return Err("invalid core edge gauge");
    }
    let mut w = vec![Q::one(); d * d];
    for i in 0..d {
        w[(d - 1) * d + i] = a[i].clone();
        w[i * d + d - 1] = b[d - 1 - i].clone();
    }
    let gauge = B::new([d - 1, d - 1, 0], w)?;
    let mut out = vec![std::array::from_fn(|_| Q::zero()); (d + 1) * (d + 1)];
    for k in 0..3 {
        let physical = B::new([1, 1, 0], corners.iter().map(|h| h[k].clone()).collect())?;
        for (h, v) in out.iter_mut().zip(gauge.product(&physical)?.values) {
            h[k] = v;
        }
    }
    if out.iter().any(|h| h[2] <= Q::zero()) {
        return Err("nonpositive core weights");
    }
    Ok(out)
}

/// First hit with lateral velocity v per unit depth. The invariant is
/// p=(X,Y)-vZ; inverse axial coordinate t=Z/depth(p). The active wall
/// has gradient -e_i/v_i for depth(p); the opposite face has zero gradient.
pub(crate) fn certify_spatial(
    a: &Net,
    b: &Net,
    v: &Point,
    axis: usize,
    range: [Q; 2],
    cap: &Q,
) -> Result<Proof> {
    let [lo, hi] = range;
    if lo <= Q::zero()
        || hi < lo
        || a.len() != b.len()
        || a.len() < 2
        || axis > 2
        || v.iter().any(Zero::is_zero)
        || a.iter()
            .zip(b)
            .any(|(x, y)| x[2] <= Q::zero() || x[2] != y[2])
    {
        return Err("invalid spatial sweep");
    }
    let h = Q::one() + norm2(v);
    // The projected derivative of a planar column z is affine in depth
    // fraction. At a lateral exit i its squared length is
    // (z_i² + cross(z,v)²)/v_i². At the entry it is just |z|².
    let last = if axis < 2 {
        v[axis].pow(2).recip().max(Q::one())
    } else {
        Q::one()
    };
    let bounds = |columns: &[Point]| {
        let mut forward = Q::zero();
        let mut back = Q::zero();
        for z in columns {
            let start = norm2(z);
            let shear = cross2(z, v).pow(2);
            forward = forward.max(start.clone());
            if axis < 2 {
                forward = forward.max((z[axis].pow(2) + &shear) / v[axis].pow(2));
            }
            // Top two inverse rows are M^-1 [I | -v].
            back = back.max(start + shear);
        }
        (forward, back)
    };
    prove(&columns(a, b)?, &(cap * cap), 8, &|r, t, d| {
        let (f, g) = bounds(r);
        let (j, k) = bounds(t);
        let direct = f + j + &h * &hi * &hi;
        let inverse = (g + k) / d.pow(2) + &last / lo.pow(2);
        Proof {
            det_lower: d * &lo,
            kappa2_squared_upper: direct * inverse,
            leaves: 1,
        }
    })
    .ok_or(OBLIQUE_QUALITY)
}
