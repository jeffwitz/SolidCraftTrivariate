//! Match speeds on complete, straight material intervals. Work in the
//! original cutting frame and move only the two interior Bézier handles.
use super::*;

pub(super) fn width(row: [&H; 4], unit: &[Q; 3]) -> Option<Q> {
    let [a, b, c, d] = row;
    if a[3] != d[3] || a[3] <= Q::zero() {
        return None;
    }
    let v: [Q; 3] = std::array::from_fn(|k| &d[k] - &a[k]);
    let length: Q = unit.iter().zip(&v).map(|(x, y)| x * y).sum();
    let three = Q::from_integer(3.into());
    if length <= Q::zero()
        || (0..3).any(|k| &length * &unit[k] != v[k])
        || (0..4).any(|k| {
            (&b[k] - &a[k]) * &three != &d[k] - &a[k] || (&d[k] - &c[k]) * &three != &d[k] - &a[k]
        })
    {
        return None;
    }
    Some(length / &a[3])
}

pub(super) fn starts(e: &Element, d: usize) -> impl Iterator<Item = usize> + '_ {
    (0..64).filter(move |k| k / d % 4 == 0).map(|k| e.first + k)
}

fn spread(m: &Mesh, group: &[usize], d: usize, unit: &[Q; 3]) -> Option<(Q, Q)> {
    let mut widths_list = Vec::new();
    for &i in group {
        let e = &m.elements[i];
        if e.kind != Kind::Hex {
            return None;
        }
        for k in starts(e, d) {
            widths_list.push(width([0, 1, 2, 3].map(|j| &m.points[k + j * d]), unit)?);
        }
    }
    Some((
        widths_list.iter().min()?.clone(),
        widths_list.into_iter().max()?,
    ))
}

// On a rounded strip W'(0)=-1 and the Cartesian height speed
// equals its thickness. Infer the gauge slope per physical length
// from the actual homogeneous handles. Never change that strip.
fn upper(m: &Mesh, i: usize, d: usize, unit: &[Q; 3]) -> Option<Q> {
    let a = &m.points[m.elements[i].first];
    let b = &m.points[m.elements[i].first + d];
    if b[3] >= a[3] {
        return None;
    }
    let speed: Q = (0..3)
        .map(|k| (&b[k] * &a[3] - &a[k] * &b[3]) * &unit[k])
        .sum();
    (speed > Q::zero()).then(|| (&a[3] - &b[3]) * &a[3] / speed)
}

pub(super) fn groups(m: &Mesh, axis: usize) -> Vec<Vec<usize>> {
    let mut ids: Vec<_> = (0..m.elements.len()).collect();
    for f in m.faces.iter().filter(|f| f.axis != axis) {
        let [a, b] = f.pair.map(|i| root(&mut ids, i));
        ids[b] = a;
    }
    let mut out = BTreeMap::<usize, Vec<usize>>::new();
    for i in 0..ids.len() {
        out.entry(root(&mut ids, i)).or_default().push(i);
    }
    out.into_values().collect()
}

pub(super) fn adapt(m: &mut Mesh, axis: usize, unit: &[Q; 3]) -> Result<()> {
    paced(m, axis, unit, None)
}

pub(super) fn paced(
    m: &mut Mesh,
    axis: usize,
    unit: &[Q; 3],
    pace: Option<&super::pace::Pace>,
) -> Result<()> {
    let d = STRIDE[axis];
    let groups = groups(m, axis);
    let mut collar = BTreeMap::new();
    let mut sides = vec![[0, 0]; m.elements.len()];
    for f in m.faces.iter().filter(|f| f.axis == axis) {
        let [i, j] = f.pair;
        sides[i][1] += 1;
        sides[j][0] += 1;
        if axis == 1 {
            if let Some(k) = upper(m, j, d, unit) {
                collar.insert(i, k);
            }
        }
    }
    for group in groups {
        let Some((lo, hi)) = spread(m, &group, d, unit) else {
            continue;
        };
        let mut slopes = group.iter().filter_map(|i| collar.get(i));
        let gauge = slopes.next().cloned().unwrap_or_else(Q::zero);
        if slopes.any(|g| *g != gauge) {
            return Err("line_inconsistent_gauge");
        }
        if lo == hi && gauge.is_zero() && pace.is_none() {
            continue;
        }
        // The sheet uses a positive step at most h. Each ruling
        // has width >= 3h, by convexity with its positive weights.
        // Two equal steps at the more connected end give zero second
        // derivative there. A tie reserves one step for each end.
        let h = &lo / Q::from_integer(3.into());
        let factor = Q::one() + &gauge * &h;
        let priority = [0, 1].map(|side| group.iter().map(|&i| sides[i][side]).sum::<usize>());
        for i in group {
            for j in starts(&m.elements[i], d) {
                let speed = pace.map_or_else(
                    || h.clone(),
                    |v| &h * &v[i][(j - m.elements[i].first) / STRIDE[0]],
                );
                let a = &m.points[j];
                let b = &m.points[j + 3 * d];
                let mut u = a.clone();
                let mut v = b.clone().map(|x| x * &factor);
                for k in 0..3 {
                    let step = &speed * &unit[k] * &a[3];
                    u[k] += &step;
                    v[k] -= if gauge.is_zero() {
                        step.clone()
                    } else {
                        &h * &unit[k] * &a[3]
                    };
                    if gauge.is_zero() && priority[0] > priority[1] {
                        v[k] = &u[k] + &step;
                    } else if gauge.is_zero() && priority[1] > priority[0] {
                        u[k] = &v[k] - &step;
                    }
                }
                m.points[j + d] = u;
                m.points[j + 2 * d] = v;
            }
        }
    }
    Ok(())
}
