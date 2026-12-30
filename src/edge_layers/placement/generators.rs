//! A transverse cut needed at one wall can leave a zero-width interval
//! at an unrelated rounding. Re-space the *whole* straight column,
//! including its internal vertices. Never move a selected point or a
//! change of support or of design identity. This proposal is made only
//! on a disposable complex and must pass all of the usual certificates.
use super::*;

pub(super) fn distribute(s: &mut Stock, source: &WideNurbsBody, chosen: &Set<usize>) -> Result<()> {
    let carrier = s.tubes.values().next().ok_or("no ruling direction")?;
    if s.tubes
        .values()
        .chain(s.bows.values())
        .any(|t| dot(&t.axis, &carrier.axis).abs() != Q::one())
    {
        return Err("nonparallel ruling directions");
    }
    let mut chains = Map::<usize, Vec<usize>>::new();
    for &[a, b] in s.topology.edge_cells.keys() {
        if carrier.radial(&s.view.points[a]) == carrier.radial(&s.view.points[b]) {
            chains.entry(a).or_default().push(b);
            chains.entry(b).or_default().push(a);
        }
    }
    let mut fixed = Set::new();
    for (&v, list) in &chains {
        if list.len() != 2
            || chosen.contains(&v)
            || is_trim(s, source, &carrier.axis, v, [list[0], list[1]])
        {
            fixed.insert(v);
        }
    }
    for &start in &fixed {
        for &next in &chains[&start] {
            let path = between(&chains, &fixed, start, next)?;
            let m = path.len() - 1;
            if m < 2 || path[m] <= start {
                continue;
            }
            let x = s.view.points[start].clone();
            let delta = difference(&s.view.points[path[m]], &x);
            if path.windows(2).any(|p| {
                !dot(
                    &delta,
                    &difference(&s.view.points[p[1]], &s.view.points[p[0]]),
                )
                .is_positive()
            }) {
                return Err("nonmonotone generator");
            }
            for (i, &id) in path.iter().enumerate().take(m).skip(1) {
                s.view.points[id] = add(&x, &mul(&delta, &fraction(i as i64, m as i64)));
            }
        }
    }
    // Both ends of every exterior circular arc must have moved together.
    s.angular()?;
    Ok(())
}

fn between(
    chains: &Map<usize, Vec<usize>>,
    fixed: &Set<usize>,
    start: usize,
    next: usize,
) -> Result<Vec<usize>> {
    let mut path = vec![start, next];
    while !fixed.contains(path.last().unwrap()) {
        let t = path.len();
        if t > chains.len() {
            return Err("cyclic generator");
        }
        let k = chains[&path[t - 1]]
            .iter()
            .find(|&&k| k != path[t - 2])
            .ok_or("broken generator")?;
        path.push(*k);
    }
    Ok(path)
}

// Along a tube, neighbouring arcs may belong to different design
// entities. Keep each entity on its own side of the generator. Check
// ancestry *across* the movable station, not between adjacent arcs.
fn is_trim(s: &Stock, source: &WideNurbsBody, axis: &Point3, v: usize, ends: [usize; 2]) -> bool {
    let Some(faces) = s.topology.at.get(&v) else {
        return false;
    };
    let mut support = None;
    for f in faces {
        let tag = &source.boundary_regions[s.view.regions[f]];
        if !dot(axis, &s.normals[f]).is_zero()
            || *support.get_or_insert(&tag.feature) != &tag.feature
        {
            return true;
        }
        if f.contains(&ends[0]) == f.contains(&ends[1]) {
            return true;
        }
        let Some(pair) = rim(s.topology.cycle[f])
            .into_iter()
            .find(|e| e.contains(&v) && !ends.iter().any(|w| e.contains(w)))
            .and_then(|e| s.topology.boundary.get(&e))
        else {
            return true;
        };
        let Some(g) = pair.iter().find(|&g| g != f) else {
            return true;
        };
        let other = &source.boundary_regions[s.view.regions[g]];
        if other.lineage != tag.lineage || f.contains(&ends[0]) == g.contains(&ends[0]) {
            return true;
        }
    }
    false
}
