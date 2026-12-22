//! Last resort for an exact chain that cannot be encoded. Never round a
//! volume net or use the ideal motion to qualify the rounded Jacobian.
use super::*;
use crate::exact::{polynomial as p, regular};
use crate::tolerance::APPROX;

fn at(m: &Station, x: &Q, y: &Q) -> Point3 {
    from_fn(|i| &m[i] * x + &m[4 + i] * y + &m[8 + i])
}
fn bound(a: &[Station], b: &[Station], rect: &[[Q; 2]; 2]) -> Q {
    let mut pos = Q::zero();
    let mut delta = Q::zero();
    let mut dw = Q::zero();
    for (m, h) in a.iter().zip(b) {
        dw = dw.max((&m[11] - &h[11]).abs());
        for x in &rect[0] {
            for y in &rect[1] {
                let u = at(m, x, y);
                let d = difference(&at(h, x, y), &u);
                pos = pos.max(u.iter().map(Signed::abs).sum::<Q>() / &m[11]);
                delta = delta.max(d.iter().map(Signed::abs).sum());
            }
        }
    }
    let w = b.iter().map(|m| &m[11]).min().unwrap();
    (delta + dw * pos) / w
}

/// N(s) = cross of the first two matrix columns. With W>0, the sign of
/// N(s)·(X(t)-X(s))/(t-s) proves both orientation (diagonal) and strict
/// separation by each station plane. After clearing weights, the divided
/// difference is bilinear in (s,t) for a quadratic. Test t=0,1 exactly.
fn planes(columns: &[Station], rect: &[[Q; 2]; 2]) -> Result<()> {
    let m = bezier::elevate(columns, 2)?;
    let poly =
        |k: usize| p::bernstein_to_power(&m.iter().map(|h| h[k].clone()).collect::<Vec<_>>());
    let normal: [p::Polynomial; 3] = from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        p::sub(
            &p::mul(&poly(j), &poly(4 + k)),
            &p::mul(&poly(k), &poly(4 + j)),
        )
    });
    for x in &rect[0] {
        for y in &rect[1] {
            let edge = |i: usize, j: usize| -> Point3 {
                let a = at(&m[i], x, y);
                let b = at(&m[j], x, y);
                let scale = n(if j - i == 1 { 2 } else { 1 });
                from_fn(|k| &scale * (&b[k] * &m[i][11] - &a[k] * &m[j][11]))
            };
            let middle = edge(0, 2);
            for (u, v) in [(edge(0, 1), middle.clone()), (middle, edge(1, 2))] {
                let mut margin = vec![Q::zero()];
                for i in 0..3 {
                    let slope = vec![u[i].clone(), &v[i] - &u[i]];
                    margin = p::add(&margin, &p::mul(&normal[i], &slope));
                }
                if !p::power_to_bernstein(&margin, 5)?
                    .iter()
                    .all(Signed::is_positive)
                {
                    return Err("indeterminate: rounded path station separation".into());
                }
            }
        }
    }
    Ok(())
}

pub(super) fn compile(
    section: &RegularSection,
    frame: &Frame,
    mut parts: Vec<Segment>,
) -> Result<Solid> {
    let rect = from_fn(|d| rigid::support(section, d));
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into()) / n(100);
    // One binary lattice in a continuous gauge. The error is from the exact
    // requested world-space path, not from an already rounded pose.
    let grid = n(1 << 28);
    let mut gauge = Q::one();
    let mut error = Q::zero();
    let mut last = None;
    for part in &mut parts {
        for u in part.columns.iter_mut().flatten() {
            *u *= &gauge
        }
        gauge = part.columns.last().unwrap()[11].clone();
        let mut stored = vec![];
        for (i, c) in part.columns.iter().enumerate() {
            if i == 0 {
                if let Some(h) = last.take() {
                    stored.push(h);
                    continue;
                }
            }
            stored.push(from_fn(|k| (&c[k] * &grid).round() / &grid));
        }
        last = stored.last().cloned();
        if !stored.iter().all(|m| m[11].is_positive()) {
            return Err("nonpositive rounded station weight".into());
        }
        error = error.max(bound(&part.columns, &stored, &rect));
        if error > limit {
            return Err("rounded path exceeds transport budget".into());
        }
        planes(&stored, &rect)?;
        part.columns = stored;
    }
    separate::prove(section, frame, &parts, false)?;
    let mut solid = store::lift(section, &parts, false)?;
    solid.matrix_error_mm = error;
    solid.quality = Quality::Certified;
    for p in &solid.body.parents {
        for cell in p
            .extract_bezier()
            .map_err(|_| "rounded station span extraction")?
        {
            let b = cell.block;
            if regular::certify(
                b.degrees,
                &b.controls,
                &Q::from_integer(SHARED_MAX_KAPPA.into()),
            )
            .is_err()
            {
                solid.quality = Quality::Indeterminate;
                return Ok(solid);
            }
        }
    }
    Ok(solid)
}
