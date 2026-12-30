//! Classify exterior entries from persistent owners, then prove the
//! support and incidence of every strip before moving a control.
use super::*;
type Face = (usize, bool);
fn owner(face: &DesignBoundaryRegion) -> Result<&str> {
    face.lineage.field("operation_id")?.text()
}

fn prismatic(grid: &Grid, c: &Patch, k: usize, front: bool, slot: Slot) -> Result<()> {
    let p = c.parent;
    if p.shape[k] != 2 {
        return Err("nonlinear depth parameter");
    }
    let depth = slot.0;
    for i in surface(p.shape, k, front) {
        let j = at(i, k, usize::from(!front));
        let a = c.get(i);
        let b = c.get(j);
        if p.controls[index(p.shape, i)][3] != p.controls[index(p.shape, j)][3]
            || tangents(depth).iter().any(|&u| a[u] != b[u])
        {
            return Err("varying projected margin section");
        }
        let count = if grid.guards.get(&(depth, !slot.1)) == Some(&true) {
            2
        } else {
            1
        };
        if (&b[depth] - &a[depth]) * inward(slot.1) <= &grid.reach * fraction(count, 1) {
            return Err("insufficient free depth for margin");
        }
    }
    Ok(())
}
fn entry(
    faces: &Map<Face, usize>,
    src: &WideNurbsBody,
    grid: &Grid,
    c: &Patch,
    slot: Slot,
) -> Result<Option<Face>> {
    let k = slot.0;
    let bound = &grid.limits[k][slot.1 as usize];
    if c.xyz
        .iter()
        .all(|v| (&v[k] - bound) * inward(slot.1) >= grid.reach)
    {
        return Ok(None);
    }
    let mut matched = None;
    for (&(a, top), &f) in faces {
        if !c.on(a, top, k, bound) {
            continue;
        }
        if owner(&src.boundary_regions[f])? != grid.jobs[&slot].entry || matched.is_some() {
            return Err("ambiguous margin entry owner");
        }
        prismatic(grid, c, a, top, slot)?;
        matched = Some((a, top));
    }
    matched.map(Some).ok_or("interior chart in free margin")
}

fn plane(grid: &Grid, c: &Patch, axis: usize, upper: bool) -> Option<Face> {
    (0..3)
        .flat_map(|k| [(k, false), (k, true)])
        .find(|&(k, t)| c.on(axis, upper, k, &grid.limits[k][t as usize]))
}

pub(super) fn find(src: &WideNurbsBody, grid: &Grid, charts: &mut [Patch]) -> Result<Vec<Landing>> {
    let mut by_parent = Map::new();
    for (id, f) in src.boundary_regions.iter().enumerate() {
        let r = &f.region;
        by_parent
            .entry(r.parent_id.as_str())
            .or_insert_with(Vec::new)
            .push((id, r));
    }
    let mut found = Vec::new();
    for (id, c) in charts.iter_mut().enumerate() {
        let local = by_parent
            .get(c.parent.id.as_str())
            .map_or(&[][..], |v| &v[..]);
        let faces: Map<_, _> = local
            .iter()
            .filter(|(_, r)| r.domain == [unit(); 2])
            .map(|(f, r)| ((r.axis, r.upper), *f))
            .collect();
        for (&slot, job) in &grid.jobs {
            let Some((axis, front)) = entry(&faces, src, grid, c, slot)? else {
                continue;
            };
            if faces.len() != local.len() {
                return Err("partial design face at margin");
            }
            if let Some(other) = c.entries.insert((axis, front), slot) {
                if other.0 != slot.0
                    || other.1 != slot.1
                    || other.2.is_none()
                    || slot.2.is_none()
                    || other.2 == slot.2
                {
                    return Err("independent sheets on one entry");
                }
            }
            for (&(wall, upper), &side) in &faces {
                if wall == axis {
                    continue;
                }
                let flat = plane(grid, c, wall, upper);
                let pick = match &job.motion {
                    Motion::Slide(u) => flat == Some((3 - slot.0, *u)),
                    Motion::Radial { .. } => flat.is_none(),
                };
                if !pick {
                    if flat.is_none() {
                        // A translated rail only changes controls on the
                        // named support. Other extruded walls can cross
                        // the guide unchanged if they clear that plane.
                        let Motion::Slide(u) = job.motion else {
                            return Err("unrelated wall in free margin");
                        };
                        let j = 3 - slot.0;
                        if surface(c.parent.shape, wall, upper).any(|pos| {
                            (&c.get(pos)[j] - &grid.limits[j][u as usize]) * inward(u)
                                <= grid.setback(&job.treatment.d)
                        }) {
                            return Err("unrelated wall intersects translated guide");
                        }
                    }
                    continue;
                }
                if owner(&src.boundary_regions[side])? != job.wall {
                    return Err("unverified wall owner at margin");
                }
                found.push(Landing {
                    id,
                    side,
                    axis,
                    front,
                    wall,
                    upper,
                    slot,
                })
            }
        }
        let mut depth = [None; 3];
        for (&(k, _), slot) in &c.entries {
            if depth[slot.0].replace(k).is_some_and(|a| a != k) {
                return Err("ambiguous chart directions");
            }
        }
    }
    for &slot in grid.jobs.keys() {
        certify(grid, charts, &found, slot)?;
    }
    Ok(found)
}

fn certify(grid: &Grid, charts: &[Patch], list: &[Landing], slot: Slot) -> Result<()> {
    // Orient each rational arc by its angular derivative. Every endpoint
    // must have a single successor and the directed chain must close once.
    let mut chain = Map::new();
    let mut turns = 0;
    let mut segments = vec![];
    for &s in list.iter().filter(|s| s.slot == slot) {
        let c = &charts[s.id];
        let u = s.along();
        let p = c.parent;
        let degree = p.degrees[u];
        if p.knots[u]
            .chunk_by(|x, y| x == y)
            .skip(1)
            .take_while(|r| r[0] != Ratio::one())
            .any(|line| line.len() != degree)
        {
            return Err("unresolved angular pieces");
        }
        for start in (0..p.shape[u] - 1).step_by(degree) {
            let h = (start..=start + degree)
                .map(|i| s.station(i, p))
                .collect::<Vec<_>>();
            match &grid.jobs[&slot].motion {
                Motion::Slide(_) => {
                    let x = h.iter().map(|&i| c.get(i)[0].clone()).collect::<Vec<_>>();
                    if !x.windows(2).all(|z| z[0] < z[1]) && !x.windows(2).all(|z| z[0] > z[1]) {
                        return Err("non-monotone straight margin");
                    }
                    let mut pair = [x[0].clone(), x[degree].clone()];
                    pair.sort();
                    segments.push(pair)
                }
                Motion::Radial { center, radius } => {
                    let [a, b] = arc(c, &h, slot.0, center, radius, &grid.jobs[&slot].treatment.d)?;
                    turns += usize::from(
                        a[1].is_negative() && !b[1].is_negative() && &a[0] * &b[1] > &a[1] * &b[0],
                    );
                    if chain.insert(a, b).is_some() {
                        return Err("duplicate directed arc on a margin");
                    }
                }
            }
        }
    }
    if slot.2.is_some() {
        segments.sort();
        let [mut x, end] = grid.limits[0].clone();
        for [start, next] in segments {
            if start != x {
                return Err("gap in straight margin");
            }
            x = next;
        }
        if x != end {
            return Err("incomplete stock rail");
        }
    } else {
        if turns != 1 {
            return Err("margin does not wind exactly once");
        }
        let start = chain
            .keys()
            .next()
            .ok_or("missing circular margin")?
            .clone();
        let mut current = start.clone();
        while let Some(next) = chain.remove(&current) {
            current = next;
        }
        if current != start || !chain.is_empty() {
            return Err("open or disconnected margin");
        }
    }
    Ok(())
}

/// Every span stays in an open half-plane about the centre. Its signed
/// angle therefore moves by less than pi. The directed endpoints count
/// turns across the positive ray, with lower-inclusive ownership of zero.
/// The attachment also requires each endpoint to have exactly one mate.
fn arc(c: &Patch, h: &[Index], axis: usize, center: &Point3, r: &Q, d: &Q) -> Result<[[Q; 2]; 2]> {
    let offsets = h
        .iter()
        .map(|&i| [0, 3 - axis].map(|a| &c.get(i)[a] - &center[a]))
        .collect::<Vec<_>>();
    let a = &offsets[0];
    let b = &offsets[offsets.len() - 1];
    let sep = [0, 1].map(|j| &a[j] + &b[j]);
    if offsets
        .iter()
        .any(|q| (&q[0] * &sep[0] + &q[1] * &sep[1]) <= Q::zero())
    {
        return Err("ambiguous angular branch");
    }
    let w = h.iter().map(|&a| c.weight(a)).collect::<Vec<_>>();
    let [x, y] = [0, 1].map(|j| {
        poly::bernstein_to_power(
            &offsets
                .iter()
                .zip(&w)
                .map(|(p, v)| &p[j] * v)
                .collect::<Vec<_>>(),
        )
    });
    let weight = poly::bernstein_to_power(&w);
    let forward = support_check::certify_arc(&x, &y, &weight, r, d)?;
    let (a, b) = if forward { (a, b) } else { (b, a) };
    Ok([a.clone(), b.clone()])
}
