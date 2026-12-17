//! With only one smooth direction the constraint graph after C0 gluing
//! decomposes into cubic strings. These are the normalized minimal-support
//! columns of the local constraint nullspace. A C0 end may be shared.
use super::*;

pub(super) struct Joint {
    pub(super) site: [usize; 4],
    pub(super) order: usize,
    pub(super) t: Q,
}

fn joints(m: &Mesh, ids: &[usize]) -> Result<BTreeMap<usize, Joint>> {
    let mut out = BTreeMap::new();
    for f in m.faces.iter().filter(|f| f.order > 0) {
        let [l, r] = f.pair.map(|i| m.elements[i].first);
        let d = STRIDE[f.axis];
        for k in (0..64).filter(|i| i / d % 4 == 0) {
            let site = [l + d, l + 2 * d, r + d, r + 2 * d].map(|i| ids[i + k]);
            let entry = out.entry(ids[l + 3 * d + k]).or_insert_with(|| Joint {
                site,
                order: f.order,
                t: f.left.clone(),
            });
            if site != entry.site || entry.t != f.left {
                return Err("post_branched_jet");
            }
            entry.order = entry.order.max(f.order);
        }
    }
    Ok(out)
}

fn mix(a: usize, b: usize, t: Q) -> Row {
    vec![(a, Q::one() - &t), (b, t)]
}

pub(super) fn substitute(p: &mut [H], rows: &mut [Row], js: &BTreeMap<usize, Joint>) -> Result<()> {
    let mut left = BTreeMap::new();
    let mut right = BTreeMap::new();
    for j in js.values().filter(|j| j.order == 2) {
        let [_, b, d, _] = j.site;
        if left.insert(b, j).is_some() || right.insert(d, j).is_some() {
            return Err("post_branched_string");
        }
    }
    // Recover the polar value at the previous, shared and next knots.
    // Read the unmodified left neighbour even on consecutive C2 faces.
    let mut replacements = vec![];
    for (&b, j) in &left {
        let [a, _, d, e] = j.site;
        let t = &j.t;
        let u = Q::one() - t;
        let g = std::array::from_fn(|k| (&p[b][k] - &u * &p[a][k]) / t);
        replacements.push((b, g));
        rows[b] = if let Some(prev) = right.get(&a) {
            let h = t * &prev.t / (Q::one() - &prev.t);
            mix(prev.site[1], b, (t + &h) / (Q::one() + h))
        } else {
            mix(a, b, t.clone())
        };
        rows[d] = if let Some(next) = left.get(&e) {
            let h = &u * (Q::one() - &next.t) / &next.t;
            mix(b, e, t / (Q::one() + h))
        } else {
            mix(b, e, t.clone())
        };
    }
    for (i, v) in replacements {
        p[i] = v;
    }
    for (&f, j) in js {
        let [_, b, d, _] = j.site;
        let mut r = BTreeMap::new();
        for (i, w) in mix(b, d, j.t.clone()) {
            for (k, v) in &rows[i] {
                *r.entry(*k).or_insert_with(Q::zero) += &w * v;
            }
        }
        rows[f] = r.into_iter().collect();
    }
    Ok(())
}

pub(super) fn build(m: Mesh, ids: Vec<usize>) -> Result<Spline> {
    let js = joints(&m, &ids)?;
    let c0_dimension = ids.iter().enumerate().filter(|(i, j)| *i == **j).count();
    let mut basis = m.points.clone();
    let mut unique: Vec<Row> = (0..ids.len()).map(|i| vec![(i, Q::one())]).collect();
    substitute(&mut basis, &mut unique, &js)?;
    let mut index = vec![None; ids.len()];
    let mut controls = vec![];
    let mut rows = vec![];
    for (i, id) in ids.into_iter().enumerate() {
        let mut r = unique[id].clone();
        for (j, w) in &mut r {
            if *w <= Q::zero() || basis[*j][3] <= Q::zero() {
                return Err("post_positive");
            }
            *j = *index[*j].get_or_insert_with(|| {
                controls.push(basis[*j].clone());
                controls.len() - 1
            });
        }
        if r.iter().map(|(_, w)| w).sum::<Q>() != Q::one() || apply(&controls, &r) != m.points[i] {
            return Err("post_recovery");
        }
        rows.push(r)
    }
    if controls.len() + js.values().map(|j| j.order).sum::<usize>() != c0_dimension {
        return Err("post_dimension");
    }
    Ok(Spline {
        elements: m.elements,
        faces: m.faces,
        controls,
        rows,
        c0_dimension,
    })
}
