//! A whole face is a tensor product after removing its denominator.
//! For W_left = c W_right, equality of displacement is equality of the
//! two polynomial numerators after multiplication by c. A common tensor
//! belongs to the intersection in each direction (apply coordinate
//! functionals along the other axis), hence to their tensor product.
//! Compute that space one line at a time, prove proportionality on *all*
//! weight controls in that space and only then emit joint equations.
//! Clipped faces and other weights keep the general collocation path.
use super::*;

struct Line {
    left: usize,
    rows: Vec<Row>,
}

impl Line {
    fn build(a: &Patch, b: &Patch, j: &VolumeInterface, i: usize) -> Result<Self> {
        let l = source_tangent(j.orientation, i);
        let u = tangent_axes(j.first.axis)[i];
        let v = tangent_axes(j.second.axis)[l];
        let (left, right) = (a.shape[u], b.shape[v]);
        let mut knots = b.knots[v].clone();
        let flip = reversed(j.orientation, i);
        if flip {
            knots.reverse();
            for z in &mut knots {
                *z = int(1) - &*z;
            }
        }
        let rows = if a.degrees[u] == b.degrees[v] && a.knots[u] == knots {
            let identity = |k| Row::from([(k, int(1))]);
            (0..left)
                .map(identity)
                .chain((0..right).map(|k| identity(if flip { right - 1 - k } else { k })))
                .collect()
        } else {
            // The right B-splines are independent on a whole knot domain.
            // Eliminate them first so that every free slot is on the left.
            let mut sys = Elimination::default();
            for [x, y] in raw_pairs(a, b, j, i)? {
                let mut row = Row::from_iter(x);
                row.extend(y.into_iter().map(|(i, f)| (left + i, -f)));
                sys.impose_ordered(row, left)?;
            }
            if (left..left + right).any(|k| !sys.rank.contains_key(&k)) {
                return Err("incomplete whole-face trace".into());
            }
            let mut rows = sys.expanded(left + right);
            stabilize(&mut rows, left);
            rows
        };
        Ok(Self { left, rows })
    }

    fn side(&self, second: bool) -> &[Row] {
        if second {
            &self.rows[self.left..]
        } else {
            &self.rows[..self.left]
        }
    }
}

// Replace an anchor if another left coefficient amplifies it. This
// strictly increases the absolute determinant of the anchor minor.
// There are finitely many minors and no floating threshold.
fn stabilize(rows: &mut [Row], n: usize) {
    loop {
        let Some((i, &j, _)) = rows[..n]
            .iter()
            .enumerate()
            .flat_map(|(i, r)| r.iter().map(move |(j, z)| (i, j, z.abs())))
            .max_by(|a, b| a.2.cmp(&b.2))
            .filter(|(_, _, c)| *c > int(1))
        else {
            break;
        };
        let mut substitution = rows[i].clone();
        let scale = -substitution.remove(&j).unwrap();
        substitution.insert(i, int(-1));
        for z in substitution.values_mut() {
            *z /= &scale;
        }
        for row in rows.iter_mut() {
            if let Some(w) = row.remove(&j) {
                add(row, &substitution, &w);
            }
        }
    }
}

fn slot(p: &Patch, face: &BoundaryRegion, x: usize, y: usize, swap: bool) -> usize {
    let [u, v] = tangent_axes(face.axis);
    let mut at = [0; 3];
    if face.upper {
        at[face.axis] = p.shape[face.axis] - 1;
    }
    [at[u], at[v]] = if swap { [y, x] } else { [x, y] };
    index(p.shape, at)
}

pub(super) fn connect(
    e: &mut Elimination,
    base: usize,
    a: &Patch,
    b: &Patch,
    j: &VolumeInterface,
) -> Result<bool> {
    if a.offset == b.offset {
        return Ok(false);
    }
    for f in [&j.first, &j.second] {
        if f.domain.iter().any(|d| d.map(q) != [int(0), int(1)]) {
            return Ok(false);
        }
    }
    let xs = Line::build(a, b, j, 0)?;
    let ys = Line::build(a, b, j, 1)?;
    let anchor = |i, k| slot(a, &j.first, i, k, false);
    let mut scale = None;
    let mut pending = Vec::new();
    for (p, f, second) in [(a, &j.first, false), (b, &j.second, true)] {
        for (x, r) in xs.side(second).iter().enumerate() {
            for (y, s) in ys.side(second).iter().enumerate() {
                if !second && r.contains_key(&x) && s.contains_key(&y) {
                    continue;
                }
                let k = slot(p, f, x, y, second && j.orientation.swap);
                let mut z = int(0);
                for (&u, i) in r {
                    for (&v, t) in s {
                        z += i * t * &a.controls[anchor(u, v)][3];
                    }
                }
                let ratio = &z / &p.controls[k][3];
                if (!second && ratio != int(1))
                    || (second
                        && (!ratio.is_positive()
                            || ratio != *scale.get_or_insert_with(|| ratio.clone())))
                {
                    return Ok(false);
                }
                pending.push((r, s, base + p.offset + k, z));
            }
        }
    }
    // Process edge and point relations before the larger interior rows.
    pending.sort_by_key(|(r, s, _, _)| r.len() * s.len());
    for (r, s, k, z) in pending {
        let mut row = Row::from([(k, -z)]);
        for (&u, i) in r {
            for (&v, t) in s {
                let h = anchor(u, v);
                row.insert(base + a.offset + h, i * t * &a.controls[h][3]);
            }
        }
        e.impose(row)?;
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn full_weight_net_is_required_before_imposing_any_equation() -> Result<()> {
        let mut b = crate::tests::stepped([3, 5, 4], true, -9);
        for h in &mut b.parents[1].controls {
            h[2] = 2 * h[2] + 9 * h[3];
        }
        let j = &mut b.interfaces[0];
        j.first.domain = j.second.domain;
        let a = grid::patch(&b.parents[0], &Default::default(), 0)?;
        let mut other = grid::patch(&b.parents[1], &Default::default(), a.controls.len())?;
        let mut e = Elimination::default();
        let k = slot(&other, &j.second, 1, 1, false);
        let saved = other.controls[k][3].clone();
        other.controls[k][3] *= int(2);
        assert!(!connect(&mut e, 0, &a, &other, j)?);
        assert!(e.pivots.is_empty());
        other.controls[k][3] = saved;
        assert!(connect(&mut e, 0, &a, &other, j)?);
        assert_eq!(e.pivots.len(), a.shape[1] * a.shape[2]);
        Ok(())
    }
}
