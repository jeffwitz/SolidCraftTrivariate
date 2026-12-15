//! Experimental elimination after exact homogeneous jet construction.
//! Used for exporting a field basis only. Its residual is checked again
//! at independent physical face points before any downstream solve.
use super::{Result, Row};
use crate::inherited_space::val;
use std::collections::BTreeMap;
type Values = BTreeMap<usize, f64>;

fn add(row: &mut Values, other: &Values, v: f64) {
    for (&k, &x) in other {
        let term = row.entry(k).or_default();
        *term += x * v;
        if term.abs() < 64. * f64::EPSILON {
            row.remove(&k);
        }
    }
}

pub(super) fn trial(n: usize, eq: &[Row]) -> Result<(Vec<Row>, Vec<usize>)> {
    let mut pivot: Vec<Option<Values>> = vec![None; n];
    let mut order: Vec<usize> = Vec::new();
    let mut rank = vec![usize::MAX; n];
    for equation in eq {
        let scale = equation.values().map(|&x| val(x).abs()).fold(0., f64::max);
        if scale == 0. {
            continue;
        }
        let mut row: Values = equation
            .iter()
            .map(|(&i, &x)| (i, val(x) / scale))
            .collect();
        while let Some(&j) = row
            .keys()
            .filter(|&&id| pivot[id].is_some())
            .min_by_key(|&&id| rank[id])
        {
            let v = row.remove(&j).unwrap();
            add(&mut row, pivot[j].as_ref().unwrap(), v);
        }
        if let Some((&j, _)) = row.iter().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())) {
            let d = -row.remove(&j).unwrap();
            if d.abs() < 1e-10 {
                continue;
            }
            for x in row.values_mut() {
                *x /= d;
            }
            rank[j] = order.len();
            order.push(j);
            pivot[j] = Some(row);
        }
    }
    let free = (0..n).filter(|&j| pivot[j].is_none()).collect::<Vec<_>>();
    let mut map = vec![Values::new(); n];
    for (i, &j) in free.iter().enumerate() {
        map[j].insert(i, 1.);
    }
    for &j in order.iter().rev() {
        let mut row = Values::new();
        for (&k, &x) in pivot[j].as_ref().unwrap() {
            add(&mut row, &map[k], x);
        }
        map[j] = row;
    }
    for equation in eq {
        let mut residual = Values::new();
        let scale = equation.values().map(|&x| val(x).abs()).fold(0., f64::max);
        for (&j, &x) in equation {
            add(&mut residual, &map[j], val(x) / scale);
        }
        if residual.values().any(|v| !v.is_finite() || v.abs() > 1e-8) {
            return Err("trial residual");
        }
    }
    let packed = map
        .iter()
        .map(|r| {
            r.iter()
                .map(|(&j, &x)| {
                    Ok((
                        j,
                        super::packed_ratio(
                            &num_rational::BigRational::from_float(x).ok_or("nonfinite lift")?,
                        )?,
                    ))
                })
                .collect::<Result<Row>>()
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((packed, free))
}
