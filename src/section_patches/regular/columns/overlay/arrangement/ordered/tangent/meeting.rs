//! Split a touching band only when a second, taller column fills its
//! complete inner wall. No host surface is assigned to the separator.
use super::*;

pub(super) type Region = (Band, BTreeMap<P, Span>);

fn cycle(start: Span, sides: &mut BTreeMap<P, Span>) -> Result<Vec<Span>> {
    let [first, mut next] = ends(&start);
    let mut result = vec![start];
    while next != first {
        let side = sides
            .remove(&next)
            .ok_or("open circuit at shared contact")?;
        next = ends(&side)[1].clone();
        result.push(side)
    }
    Ok(result)
}

fn path(sides: &[Span]) -> Result<Loop> {
    Ok(Loop {
        recipe_id: "section".into(),
        spans: curved_skeleton::consistent_gauge(sides.to_vec())?,
    })
}

fn covering(inner: &[Span], key: &Band, others: &Groups) -> Result<[Q; 2]> {
    others
        .iter()
        .find(|((z, _), ring)| {
            z[0] <= key.0[0]
                && z[1] >= key.0[1]
                && z != &key.0
                && inner.iter().all(|edge| {
                    let mut counterpart = edge.clone();
                    reverse(&mut counterpart);
                    ring.get(&ends(edge)[1]) == Some(&counterpart)
                })
        })
        .map(|((z, _), _)| z.clone())
        .ok_or_else(|| "nonmanifold material continuation".into())
}

fn cycles(input: &Sketch, mut sides: BTreeMap<P, Span>, extra: Span) -> Result<[Vec<Span>; 2]> {
    let origin = ends(&extra)[0].clone();
    let start = sides.remove(&origin).ok_or("missing second circuit")?;
    let mut a = cycle(start, &mut sides)?;
    let mut b = cycle(extra, &mut sides)?;
    if !sides.is_empty() {
        return Err("other contours at repeated station".into());
    }
    if !orientation(input, &path(&a)?)? {
        std::mem::swap(&mut a, &mut b);
    }
    if !orientation(input, &path(&a)?)? || orientation(input, &path(&b)?)? {
        return Err("touching boundaries do not enclose one cavity".into());
    }
    // A zero angle on either side of the shared point is required.
    for (before, after) in [(&a, &b), (&b, &a)] {
        let f = &before[before.len() - 1].controls;
        let g = &after[0].controls;
        let u = planar::sub(&affine(&f[f.len() - 2]), &origin);
        let v = planar::sub(&affine(&g[1]), &origin);
        if !planar::cross2(&u, &v).is_zero() || !planar::dot(&u, &v).is_positive() {
            return Err("repeated station without opposed tangencies".into());
        }
    }
    Ok([a, b])
}

fn score(a: &[Span], i: usize, b: &[Span], j: usize) -> Option<Q> {
    let p = ends(&a[i])[0].clone();
    let q = ends(&b[j])[0].clone();
    let d = planar::sub(&q, &p);
    if norm(&d).is_zero() {
        return None;
    }
    let mut smallest = Q::one();
    for (k, v, x) in [(i, a, p), (j, b, q)] {
        let prev = &v[k - 1].controls;
        for h in [&prev[prev.len() - 2], &v[k].controls[1]] {
            let u = planar::sub(&affine(h), &x);
            let area = planar::cross2(&d, &u);
            if area.is_zero() {
                return None;
            }
            smallest = smallest.min(area.pow(2) / (norm(&u) * norm(&d)));
        }
    }
    // Rank squared angular clearance per side of the larger child.
    // The two arcs of the boundary are traversed in opposite directions.
    // Count each copy of the connector as well. This only orders trials,
    // with no angle or size threshold and no change to the certificates.
    let first = i + (b.len() - j);
    let second = (a.len() - i) + j;
    Some(smallest / Q::from_integer((first.max(second) + 1).into()))
}

fn split<T>(
    a: Vec<Span>,
    b: Vec<Span>,
    name: String,
    mut run: impl FnMut([BTreeMap<P, Span>; 2]) -> Result<T>,
) -> Result<T> {
    let (outer, inner) = (path(&a)?, path(&b)?);
    let mut candidates = vec![];
    for i in 1..a.len() {
        for j in 1..b.len() {
            if let Some(s) = score(&a, i, &b, j) {
                candidates.push((s, i, j))
            }
        }
    }
    let mut reason = None;
    candidates.sort();
    for (_, i, j) in candidates.into_iter().rev() {
        let p = ends(&a[i])[0].clone();
        let q = ends(&b[j])[0].clone();
        let mut link = Span {
            entity_id: name.clone(),
            controls: segment(&p, &q),
            source: Some(SourceRef {
                span_index: 0,
                interval: unit(),
            }),
            exact_line: true,
            corner_profile: false,
        };
        // Every potential crossing must reduce to two existing endpoints.
        if !a.iter().chain(&b).all(|s| {
            events(&link, s).is_ok_and(|pairs| {
                pairs
                    .iter()
                    .all(|pair| pair.iter().all(|x| x.is_one() || x.is_zero()))
            })
        }) {
            continue;
        }
        let mid = point(&link, &Q::new(1.into(), 2.into()));
        if !inside(&outer, &mid)? || inside(&inner, &mid)? {
            continue;
        }
        let forward = merge(&a[..i], link.clone(), &b[j..])?;
        reverse(&mut link);
        match run([forward, merge(&b[..j], link, &a[i..])?]) {
            Ok(value) => return Ok(value),
            Err(e) => {
                reason.get_or_insert(e);
            }
        }
    }
    Err(reason.unwrap_or_else(|| "no proved separator between tangent circuits".into()))
}

fn merge(a: &[Span], link: Span, b: &[Span]) -> Result<BTreeMap<P, Span>> {
    let mut edges = BTreeMap::new();
    for span in a.iter().chain([&link]).chain(b) {
        if edges.insert(ends(span)[0].clone(), span.clone()).is_some() {
            return Err("repeated station after split".into());
        }
    }
    Ok(edges)
}

fn plan<T>(
    mut groups: Groups,
    mut forks: BTreeMap<Band, Span>,
    input: &Sketch,
    mut sources: Sources,
    mut shared: BTreeSet<String>,
    mut build: impl FnMut(Vec<Region>, BTreeSet<String>, Sources, Option<&Joint>) -> Result<T>,
) -> Result<T> {
    let Some((band, branch)) = forks.pop_first() else {
        return build(groups.into_iter().collect(), shared, sources, None);
    };
    if !forks.is_empty() {
        return Err("multiple contacting bands require a coupled partition".into());
    }
    let sides = groups.remove(&band).ok_or("missing repeated band")?;
    let [a, b] = cycles(input, sides, branch)?;
    let height = covering(&b, &band, &groups)?;
    let exposure = Joint {
        at: ends(&a[0])[0].clone(),
        sides: [a[0].entity_id.clone(), a[a.len() - 1].entity_id.clone()],
        arcs: [b[0].entity_id.clone(), b[b.len() - 1].entity_id.clone()],
        heights: (0..2)
            .filter(|&j| height[j] != band.0[j])
            .map(|j| band.0[j].clone())
            .collect(),
    };
    let name = format!("partition/{}", sources.separators.len());
    if sources.owners.contains_key(&name) || !shared.insert(name.clone()) {
        return Err("separator already in use".into());
    }
    sources.separators.insert(name.clone());
    split(a, b, name, |halves| {
        let mut out: Vec<Region> = halves.map(|ring| (band.clone(), ring)).into();
        out.extend(groups.clone());
        out.sort_by(|x, y| x.0.cmp(&y.0));
        build(out, shared.clone(), sources.clone(), Some(&exposure))
    })
}

/// Exactly two distinct parents must carry a simple vertex at each
/// end of the repeated station where the taller neighbour continues.
pub(super) struct Joint {
    sides: [String; 2],
    arcs: [String; 2],
    at: P,
    heights: Vec<Q>,
}

impl Joint {
    pub(super) fn witnesses(&self, hints: &[guide::Interior]) -> Vec<GuideContact> {
        hints
            .iter()
            .filter(|h| {
                h.at == self.at
                    && self.sides.iter().all(|s| s == &h.line)
                    && self.arcs.iter().all(|a| h.arcs.contains(a))
            })
            .map(|h| GuideContact {
                line: h.line.clone(),
                guide: h.guide.clone(),
                radius_bound_mm: None,
                exact: h.exact(),
            })
            .collect()
    }

    pub(super) fn check(
        &self,
        frame: &Frame,
        body: &WideNurbsBody,
        singular: &ContactSpans,
    ) -> Result<()> {
        let xyz = |k: usize, x: &Q| x * &frame.unit + &frame.origin[k];
        let mut expected = BTreeMap::new();
        for z in &self.heights {
            expected.insert(
                [xyz(0, &self.at[0]), xyz(1, &self.at[1]), xyz(2, z)],
                BTreeSet::new(),
            );
        }
        if !singular.rails.is_empty() {
            return Err("unrelated stationary rail in a split band".into());
        }
        for v in &singular.vertices {
            let p = body
                .parents
                .iter()
                .find(|p| p.id == v.parent)
                .ok_or("lost parent at contact")?;
            let at = p
                .evaluate(v.point)
                .map_err(|_| "invalid contact coordinates")?
                .point;
            let ids = expected
                .get_mut(&at)
                .ok_or("unrelated stationary corner in a split band")?;
            if !ids.insert(&v.parent) {
                return Err("duplicate contact on one parent".into());
            }
        }
        if expected.values().any(|ids| ids.len() != 2) {
            return Err("unpaired simple vertices at the shared station".into());
        }
        Ok(())
    }
}

/// Move seams only on complete generated circles through this
/// station and their concentric bores. An arc drawn between two
/// named endpoints must keep both of them.
fn alternate(
    features: &[Feature],
    paths: &[Loop],
    forks: &BTreeMap<Band, Span>,
    align: bool,
) -> Result<Option<Vec<Loop>>> {
    if forks.len() != 1 {
        return Ok(None);
    }
    let Some(span) = forks.values().next() else {
        return Ok(None);
    };
    let at = &ends(span)[0];
    let circles = contact::generated(features)
        .zip(paths)
        .enumerate()
        .filter_map(|(i, (marked, path))| {
            if marked {
                contact::disk(path).map(|d| (i, d))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let centers = circles
        .iter()
        .filter(|(_, (c, r2))| norm(&planar::sub(at, c)) == *r2)
        .map(|(_, (c, _))| c)
        .collect::<BTreeSet<_>>();
    if centers.is_empty() {
        return Ok(None);
    }
    let mut turned = paths.to_vec();
    let mut changed = false;
    for (i, (c, _)) in &circles {
        if !centers.contains(c) {
            continue;
        }
        if align {
            let v = planar::sub(at, c);
            if v.iter().any(Zero::is_zero) {
                continue;
            }
            let Some(length) = crate::exact::polynomial::rational_sqrt(&norm(&v)) else {
                continue;
            };
            let a = &v[1] / &length;
            let b = -&v[0] / length;
            contact::turn(&mut turned[*i], c, &a, &b)?;
            changed = true;
        }
        contact::shift(&mut turned[*i], c)?;
    }
    if align && !changed {
        return Ok(None);
    }
    Ok(Some(turned))
}

pub(super) fn assemble<T>(
    features: &[Feature],
    skeleton: &Sketch,
    loops: &[Loop],
    ids: &[usize],
    sources: Sources,
    phase_free: bool,
    mut rebuild: impl FnMut(Vec<Region>, BTreeSet<String>, Sources, Option<&Joint>) -> Result<T>,
) -> Result<T> {
    let borders = |paths: &[Loop]| -> Result<_> {
        let mut forks = BTreeMap::new();
        let mut placed = vec![];
        let (groups, shared) = boundary(
            features,
            paths,
            ids,
            true,
            Some((None, &mut placed)),
            Some(&mut forks),
        )?;
        if !placed.is_empty() {
            return Err("tip review requires exact remaining intersections".into());
        }
        Ok((groups, shared, forks))
    };
    let (groups, shared, forks) = borders(loops)?;
    let mut shifted = |align: bool| -> Result<_> {
        if !phase_free {
            return Err("station has guided moves".into());
        }
        let rotated = alternate(features, loops, &forks, align)?.ok_or("no circular alternate")?;
        let (alt, seen, other) = borders(&rotated)?;
        if other.len() != 1
            || forks
                .iter()
                .any(|(b, s)| other.get(b).is_none_or(|t| ends(t)[0] != ends(s)[0]))
        {
            return Err("phase changed the contact".into());
        }
        plan(alt, other, skeleton, sources.clone(), seen, &mut rebuild)
    };
    // Align the free seam with the local contact frame before the
    // phase offset. Retain the old world-frame alternative as well.
    shifted(true)
        .or_else(|_| shifted(false))
        .or_else(|_| plan(groups, forks, skeleton, sources, shared, rebuild))
}
