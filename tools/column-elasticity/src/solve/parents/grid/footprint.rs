//! Control pairs before interface elimination. For each axis two supports
//! meet in an open span iff their knot intervals overlap strictly. Count
//! ordered pairs in each direction and then keep one triangle in 3D.
//! The interior count is a lower bound: only face slots enter the exact
//! trace and essential-condition equations, and assembly stores even
//! numerically zero blocks. The full count is a sizing estimate, not an
//! upper bound, since trace elimination can introduce more couplings.
use super::*;

fn overlaps(p: usize, t: &[Q], trim: usize) -> (u128, u128) {
    let end = t.len() - p - 1 - trim;
    let n = (end - trim) as u128;
    let mut pairs = n;
    for i in trim..end {
        for j in i + 1..end.min(i + p + 1) {
            if t[j] < t[i + p + 1] {
                pairs += 2;
            }
        }
    }
    (n, pairs)
}

fn axis(v: &WideNurbsVolume, a: usize, plan: &BTreeMap<Q, usize>) -> [(u128, u128); 2] {
    let p = v.degrees[a].max(MIN_DEGREE);
    let mut counts = BTreeMap::new();
    for x in v.knots[a].iter().copied().map(q) {
        // Elevation preserves the continuity at existing stations.
        *counts.entry(x).or_insert(p - v.degrees[a]) += 1;
    }
    for (x, &m) in plan {
        let d = counts.entry(x.clone()).or_default();
        *d = (*d).max(m);
    }
    let knots: Vec<_> = counts
        .into_iter()
        .flat_map(|(x, n)| std::iter::repeat_n(x, n))
        .collect();
    [0, 1].map(|cut| overlaps(p, &knots, cut))
}

pub(super) fn estimate(body: &WideNurbsBody, plans: &BTreeMap<String, Plan>) -> [u128; 2] {
    let mut bound = [0; 2];
    for v in &body.parents {
        let xyz = [0, 1, 2].map(|a| axis(v, a, &plans[&v.id][a]));
        for kind in [0, 1] {
            let n = xyz.iter().map(|axis| axis[kind].0).product::<u128>();
            let r = xyz.iter().map(|axis| axis[kind].1).product::<u128>();
            bound[kind] += (n + r) / 2;
        }
    }
    bound
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn grid_footprint_matches_element_adjacency_after_exact_elevation() -> Result<()> {
        let mut state = 0x9dab2a_u32;
        let mut draw = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            state as usize
        };
        for k in 0..50 {
            let b = crate::tests::stepped([3, 5, 4], k % 2 == 0, -9);
            let d = 1 + draw() % 8;
            let source = b.parents[0].elevate_degree(1, d).unwrap();
            let p = d.max(MIN_DEGREE);
            let mut plan = Plan::default();
            let n = 1 + draw() % 7;
            for x in 1..n {
                plan[1].insert(int(x as i128) / int(n as i128), 1 + draw() % p);
            }
            let prediction = axis(&source, 1, &plan[1]);
            let patch = patch(&source, &plan, 0)?;
            for cut in 0..2 {
                let mut pairs = BTreeSet::new();
                for (i, w) in patch.knots[1].windows(2).enumerate() {
                    if w[0] == w[1] {
                        continue;
                    }
                    for a in i - p..=i {
                        for b in i - p..=i {
                            if a.min(b) >= cut && a.max(b) + cut < patch.shape[1] {
                                pairs.insert((a, b));
                            }
                        }
                    }
                }
                assert_eq!(
                    prediction[cut],
                    ((patch.shape[1] - 2 * cut) as u128, pairs.len() as u128)
                );
            }
        }
        Ok(())
    }
}
