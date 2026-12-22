//! Synchronized rational ordinates over one affine coordinate. No inversion
//! by sampling: check the whole abscissa and preserve its parameter speed.
use super::{bezier::Q, polynomial as p, spline::MAX_DEGREE};
use num_traits::{One, Signed, Zero};

type Result<T> = std::result::Result<T, &'static str>;
pub(crate) type Rail = Vec<[Q; 2]>;

pub(crate) fn ordinate(points: Vec<[Q; 3]>, a: &Q, b: &Q) -> Result<Rail> {
    let power =
        |i: usize| p::bernstein_to_power(&points.iter().map(|h| h[i].clone()).collect::<Vec<_>>());
    if a >= b || power(0) != p::mul(&vec![a.clone(), b - a], &power(2)) {
        return Err("crossing requires an affine abscissa on each graph");
    }
    Ok(points.into_iter().map(|[_, y, w]| [y, w]).collect())
}

/// Numerators use the same positive weight and degree, so linear combinations
/// of the stored nets interpolate *physical* ordinates at every abscissa.
pub(crate) struct Aligned {
    pub x: Vec<Q>,
    pub w: Vec<Q>,
    pub values: Vec<Vec<Q>>,
    slopes: Vec<Q>,
}

fn slope(n: &p::Polynomial, w: &p::Polynomial) -> Result<Q> {
    let top = p::sub(&p::mul(&p::derivative(n), w), &p::mul(n, &p::derivative(w)));
    let bottom = p::mul(w, w);
    let d = p::degree(&top).max(p::degree(&bottom));
    let mut bound = Q::zero();
    for (a, b) in p::power_to_bernstein(&top, d)?
        .into_iter()
        .zip(p::power_to_bernstein(&bottom, d)?)
    {
        if !b.is_positive() {
            return Err("graph derivative denominator not certified");
        }
        bound = bound.max(a.abs() / b);
    }
    Ok(bound)
}

impl Aligned {
    pub fn from_rails(a: &Q, b: &Q, rails: &[Rail]) -> Result<Self> {
        let mut common = vec![Q::one()];
        let mut fractions = vec![];
        for rail in rails {
            let power = |i: usize| {
                p::bernstein_to_power(&rail.iter().map(|h| &h[i] / &rail[0][1]).collect::<Vec<_>>())
            };
            if rail.is_empty() || rail.iter().any(|h| !h[1].is_positive()) {
                return Err("expected a positive graph denominator");
            }
            let (n, w) = (power(0), power(1));
            if p::exact_div(&common, &w).is_none() {
                common = p::mul(&common, &w);
                if p::degree(&common) >= MAX_DEGREE {
                    return Err("graph clock exceeds native degree");
                }
            }
            fractions.push((n, w));
        }
        let x = p::mul(&common, &vec![a.clone(), b - a]);
        let mut degree = p::degree(&x);
        let mut slopes = vec![];
        let mut values = vec![];
        for (n, w) in fractions {
            slopes.push(slope(&n, &w)?);
            let y = p::mul(
                &n,
                &p::exact_div(&common, &w).ok_or("incompatible graph weight")?,
            );
            degree = degree.max(p::degree(&y));
            values.push(y);
        }
        if degree > MAX_DEGREE {
            return Err("graph exceeds native degree");
        }
        let net = |p: &p::Polynomial| p::power_to_bernstein(p, degree);
        let w = net(&common)?;
        if w.iter().any(|c| !c.is_positive()) {
            return Err("graph clock lacks positive weights");
        }
        Ok(Self {
            x: net(&x)?,
            w,
            values: values.iter().map(net).collect::<Result<_>>()?,
            slopes,
        })
    }

    /// Check **all** adjacent stations, even for cells removed by a cutter.
    pub fn gap(&self, i: usize) -> Result<Gap> {
        let lengths = self.values[i]
            .iter()
            .zip(&self.values[i + 1])
            .zip(&self.w)
            .map(|((a, b), w)| (b - a) / w);
        let lo = lengths.clone().min().ok_or("empty graph gap")?;
        if !lo.is_positive() {
            return Err("strict crossing rail order not certified");
        }
        Ok(Gap {
            lo,
            hi: lengths.max().unwrap(),
            slope: self.slopes[i].clone().max(self.slopes[i + 1].clone()),
        })
    }
}

pub(crate) struct Gap {
    lo: Q,
    hi: Q,
    slope: Q,
}

/// In the orthonormal sketch frame the only off-diagonal entries are in
/// column zero. Bound J and its inverse separately by their absolute column
/// and row sums. This reduces to the exact diagonal ratio for straight edges.
pub(crate) fn shape(dx: &Q, y: &Gap, z: &Gap, cap: &Q) -> Result<()> {
    fn norm2(x: &Q, y: &Q, z: &Q, s: &Q, t: &Q) -> Q {
        let column = (x + s + t).max(y.clone()).max(z.clone());
        let row = x.clone().max(y + s).max(z + t);
        column * row
    }
    if !dx.is_positive() {
        return Err("invalid graph slab width");
    }
    let direct = norm2(dx, &y.hi, &z.hi, &y.slope, &z.slope);
    let inverse = norm2(
        &dx.recip(),
        &y.lo.recip(),
        &z.lo.recip(),
        &(&y.slope / (dx * &y.lo)),
        &(&z.slope / (dx * &z.lo)),
    );
    if direct * inverse > cap * cap {
        return Err("orthogonal span fails closed shape bound");
    }
    Ok(())
}
