//! Exact meridian and straight-contact reduction of the rolling equations.
use super::super::trihedral;
use super::*;
use crate::exact::{polynomial::rational_sqrt, vector::dot3_q};
type Point = [Q; 3];

/// Homogeneous cubic with equal gauges at both contacts. Numerators
/// (1-t)^2, 2t² and denominator 1+t² share the factor 1-t/2.
pub(super) fn quarter(origin: &Point, offset: &[Point; 2]) -> Vec<[Q; 4]> {
    [[6, 0, 6], [1, 0, 5], [0, 4, 6], [0, 6, 6]]
        .map(|row| {
            let [a, b, w] = row.map(|x| Q::new(x.into(), 6.into()));
            from_fn(|i| {
                if i == 3 {
                    w.clone()
                } else {
                    &origin[i] * &w + &a * &offset[0][i] + &b * &offset[1][i]
                }
            })
        })
        .to_vec()
}

pub(super) fn exact(
    body: &WideNurbsBody,
    id: &str,
    k: usize,
    end: [bool; 2],
    station: [Ratio; 2],
    r: Ratio,
) -> Result<Option<envelope::Envelope>> {
    if k >= 3 || r.numerator() <= 0 {
        return Err("invalid axis or rolling radius");
    }
    let v = body.parent(id)?;
    if v.shape != [2; 3] || v.controls.iter().any(|h| h[3] != v.controls[0][3]) {
        return Ok(None);
    }
    let v = trihedral::certified_parent(body, id)?;
    let delta: [Point; 3] = from_fn(|i| trihedral::origin_chord(v, (i + k) % 3));
    for i in 0..3 {
        if !dot3_q(&delta[i], &delta[(i + 1) % 3]).is_zero() {
            return Ok(None);
        }
    }
    let point = |i: usize| {
        let h = v.controls[i];
        from_fn(|j| Q::new(h[j].into(), h[3].into()))
    };
    let mut origin: Point = point(0);
    for n in 0..8 {
        let expected = from_fn(|j| {
            (0..3)
                .filter(|i| n & (4 >> ((k + i) % 3)) != 0)
                .fold(origin[j].clone(), |s, i| s + &delta[i][j])
        });
        if point(n) != expected {
            return Ok(None);
        }
    }
    let radius = rational(r);
    let mut trims: [Vec<[Q; 2]>; 2] = from_fn(|_| vec![]);
    let mut offset = [delta[1].clone(), delta[2].clone()];
    for i in 0..2 {
        let Some(length) = rational_sqrt(&dot3_q(&offset[i], &offset[i])) else {
            return Ok(None);
        };
        if length <= radius {
            return Err("opposite wall intersects rolling cut");
        }
        let fraction = &radius / length;
        let s = if end[i] {
            Q::one() - &fraction
        } else {
            fraction.clone()
        };
        trims[i] = station.map(|u| [rational(u), s.clone()]).to_vec();
        for j in 0..3 {
            if end[i] {
                origin[j] += &offset[i][j];
                offset[i][j] = -offset[i][j].clone()
            }
            offset[i][j] *= &fraction;
        }
    }
    let controls = station
        .into_iter()
        .flat_map(|u| {
            let p = from_fn(|j| &origin[j] + &delta[0][j] * rational(u));
            quarter(&p, &offset)
        })
        .collect();
    Ok(Some(envelope::Envelope {
        degrees: [1, 3],
        controls,
        trims,
        radius,
        max_deviation_mm: Q::zero(),
        max_contact_deviation_mm: Q::zero(),
        proof_intervals: 1,
    }))
}
