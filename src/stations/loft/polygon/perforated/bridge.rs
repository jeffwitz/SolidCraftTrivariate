//! A cut open polygon has one copy of each real wall and two opposite
//! copies of every temporary seam. Only a complete strict quadrangulation
//! is a witness; a short bridge is a search order, not an admission test.
use super::*;

fn splice(r: &Ring, i: usize, h: &Ring, j: usize) -> Ring {
    let mut points = r.points[..=i].to_vec();
    let mut labels = r.labels[..i].to_vec();
    labels.push(String::new());
    let m = h.points.len();
    // Hole is CCW in input. Traverse backwards with each edge's own label.
    points.push(h.points[j].clone());
    for d in 1..=m {
        let k = (j + m - d) % m;
        points.push(h.points[k].clone());
        labels.push(h.labels[k].clone());
    }
    labels.push(String::new());
    points.extend_from_slice(&r.points[i..]);
    labels.extend_from_slice(&r.labels[i..]);
    Ring { points, labels }
}

fn search(rows: &Rows, holes: &[Rows], budget: &mut usize, width: usize) -> Option<Vec<Chart>> {
    let Some((hole, rest)) = holes.split_first() else {
        let quads = dissect(rows, budget)?;
        return Some(quads.into_iter().map(|q| chart(rows, q)).collect());
    };
    let mut choices = Vec::new();
    for i in 0..rows[0].points.len() {
        for j in 0..hole[0].points.len() {
            let cost: Q = rows
                .iter()
                .zip(hole)
                .map(|(r, h)| {
                    let v = sub(&r.points[i], &h.points[j]);
                    dot(&v, &v)
                })
                .sum();
            choices.push((cost, i, j));
        }
    }
    choices.sort();
    for (_, i, j) in choices.into_iter().take(width) {
        *budget = budget.checked_sub(rows.len())?;
        let merged = rows
            .iter()
            .zip(hole)
            .map(|(r, h)| splice(r, i, h, j))
            .collect();
        if let Some(q) = search(&merged, rest, budget, width) {
            return Some(q);
        }
    }
    None
}

pub(super) fn plan(outer: Rows, holes: &[Rows], mut budget: usize) -> Result<Vec<Chart>> {
    let m = outer[0].points.len();
    let sides = m + holes.iter().map(|h| h[0].points.len() + 2).sum::<usize>();
    if (sides + 2).saturating_pow(2) > spline::MAX_CONTROLS
        || (sides + 2) * outer.len() > spline::MAX_EXTRACTED_CELLS
    {
        return Err("loft bridge budget".into());
    }
    // Midpoints preserve the affine motion of every exterior edge and
    // both source labels. Never split the interface of a circular cage.
    let mut attempts = vec![];
    if sides % 2 == 0 {
        attempts.push(vec![]);
        for i in 0..m {
            for j in 0..i {
                attempts.push(vec![i, j]);
            }
        }
    } else {
        attempts.extend((0..m).map(|i| vec![i]));
    }
    // Give each exterior split a chance with short bridges before
    // spending the remaining budget exploring long ones. Strict turns
    // over the complete motion, not distance, decide admission.
    for width in [1, 2, usize::MAX] {
        for splits in &attempts {
            let mut rows = outer.clone();
            for &i in splits {
                for row in &mut rows {
                    row.split(i);
                }
            }
            if let Some(result) = search(&rows, holes, &mut budget, width) {
                return Ok(result);
            }
            if budget < outer.len() {
                return Err("indeterminate: loft bridge budget".into());
            }
        }
    }
    Err("indeterminate: no shared perforated polygon partition".into())
}
