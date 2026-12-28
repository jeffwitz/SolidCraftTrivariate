//! Exact pullback on both rails, including the transverse tangent planes.
use super::*;
use crate::exact::{
    polynomial::{degree, power_to_bernstein as bern, sqrt_enclosure},
    tensor_jacobian::TensorBernstein as Field,
};

pub(super) fn trims(s: &Setup, m: &Model, d: usize) -> Result<[Vec<[Q; 2]>; 2]> {
    let line = |a: &P, b: &P| -> Result<Vec<[Q; 2]>> {
        Ok(bern(a, d)?
            .into_iter()
            .zip(bern(b, d)?)
            .map(|(x, y)| [x, y])
            .collect())
    };
    Ok([
        line(&vec![s.lo.clone(), &s.hi - &s.lo], &m.x[0])?,
        line(&m.x[1], &m.x[2])?,
    ])
}

// The first two controls are A and ((1+2w) A + 2 T_A)/3 with
// weights 1 and (1+2w)/3, expressed here in a common polynomial gauge.
// The last two controls follow in reverse order from B.
fn columns(r: &Rail, other: &Rail, w: &P) -> [[P; 4]; 2] {
    let factor = mul(&other.d, &other.d);
    let common = mul(&r.d, &factor);
    let end = from_fn(|k| mul(&common, if k == 3 { &r.d } else { &r.p[k] }));
    let interior = from_fn(|k| {
        let p = add(&end[k], &scale(&mul(&end[k], w), &int(2)));
        let t = if k == 3 {
            p
        } else {
            add(&p, &scale(&mul(&factor, &r.tangent[k]), &int(2)))
        };
        scale(&t, &int(3).recip())
    });
    [end, interior]
}

pub(super) fn patch(f: &Frame, m: &Model) -> Result<([usize; 2], Vec<[Q; 4]>)> {
    let [a, b] = &m.rails;
    let [first, left] = columns(a, b, &m.w);
    let [last, right] = columns(b, a, &m.w);
    let cols = [first, left, right, last];
    let d = cols.iter().flatten().map(degree).max().unwrap();
    if d == 0 || d > crate::exact::spline::MAX_CONTROLS / 4 {
        return Err("rolling envelope degree exceeds budget");
    }
    let mut net = vec![from_fn(|_| Q::zero()); 4 * (d + 1)];
    for (j, h) in cols.iter().enumerate() {
        for k in 0..4 {
            for (i, c) in bern(&h[k], d)?.into_iter().enumerate() {
                net[4 * i + j][k] = c;
            }
        }
    }
    if net.iter().any(|h| !h[3].is_positive()) {
        return Err("nonpositive envelope weight");
    }
    regular(&net, d, &f.metric)?;
    for h in &mut net {
        let p: [Q; 3] = from_fn(|i| {
            &f.origin[i] * &h[3] + &f.radius * (0..3).map(|k| &f.axes[k][i] * &h[k]).sum::<Q>()
        });
        h[..3].clone_from_slice(&p);
    }
    Ok(([d, 3], net))
}

// A positive projection cone for each column also contains the integral
// of that column along any straight segment. Thus the projection of
// the whole rectangle is one-to-one, including its boundary.
fn regular(net: &[[Q; 4]], d: usize, g: &[Q; 3]) -> Result<()> {
    let axis = |i: usize| -> Result<[Q; 3]> {
        let v: [Q; 3] = from_fn(|k| &net[i][k] / &net[i][3] - &net[0][k] / &net[0][3]);
        let l = sqrt_enclosure(&(0..3).map(|k| &v[k] * &v[k] * &g[k]).sum(), 40)?.1;
        if l.is_zero() {
            return Err("zero envelope chord");
        }
        Ok(from_fn(|k| &v[k] * &g[k] / &l))
    };
    let field = |a: Vec<Q>| Field::new([d, 3, 0], a);
    let proj = |v: [Q; 3]| {
        field(
            net.iter()
                .map(|h| (0..3).map(|k| &h[k] * &v[k]).sum())
                .collect(),
        )
    };
    let w = field(net.iter().map(|h| h[3].clone()).collect())?;
    let xy = [proj(axis(4 * d)?)?, proj(axis(3)?)?];
    for j in 0..2 {
        let grad = |p: &Field| -> Result<Vec<Q>> {
            let mut r = p.derivative(j)?.product(&w)?;
            r.add_signed(&p.product(&w.derivative(j)?)?, -1)?;
            Ok(r.values)
        };
        if grad(&xy[j])?
            .iter()
            .zip(grad(&xy[1 - j])?)
            .any(|(x, y)| x <= &y.abs())
        {
            return Err("unproved global regularity of rolling patch");
        }
    }
    Ok(())
}
