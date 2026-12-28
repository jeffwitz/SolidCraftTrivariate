//! Resolve persistent incident names first. The exact edge witness
//! disambiguates siblings. Only tangent spans propagate a seed.
use super::*;

pub(in super::super) struct Pick {
    pub owners: BTreeSet<String>,
    pub faces: Vec<(String, String)>,
    pub at: Option<[Q; 3]>,
}

fn owns(w: &DesignBoundaryRegion, id: &str) -> bool {
    w.lineage.field("operation_id").and_then(Json::text) == Ok(id)
        || w.lineage
            .field("operation_ids")
            .and_then(Json::items)
            .is_ok_and(|v| v.iter().any(|k| k.text() == Ok(id)))
}
fn floor<'a>(body: &'a WideNurbsBody, p: &Pick) -> Result<&'a str> {
    let names: BTreeSet<_> = body
        .boundary_regions
        .iter()
        .filter(|w| w.region.axis == 2 && w.region.upper && p.owners.iter().all(|op| owns(w, op)))
        .map(|w| w.feature.as_str())
        .collect();
    require(names.len() == 1, "edge must identify a unique native floor")?;
    names.first().copied().ok_or("missing floor")
}
type End = (XY, XY);
struct Span {
    ends: [End; 2],
    circle: Option<(XY, Q)>,
}
fn cross(a: &XY, b: &XY, x: &XY) -> Q {
    (&b[0] - &a[0]) * (&x[1] - &a[1]) - (&b[1] - &a[1]) * (&x[0] - &a[0])
}
impl Span {
    fn new(ctrl: &[H]) -> Result<Self> {
        let last = ctrl.len() - 1;
        let n = normals(ctrl, last, &q(0))?;
        let ends = [0, last].map(|i| (affine(&ctrl[i]), n[i].clone().map(|v| v / &ctrl[i][2])));
        let circle = if ends[0].1 == ends[1].1 {
            None
        } else {
            Some(exact_circle(ctrl).ok_or("invalid circle")?)
        };
        Ok(Self { ends, circle })
    }
    fn contains(&self, x: &XY) -> bool {
        let [(a, _), (b, _)] = &self.ends;
        if let Some((c, r)) = &self.circle {
            let d = [&x[0] - &c[0], &x[1] - &c[1]];
            &d[0] * &d[0] + &d[1] * &d[1] == r * r
                && cross(c, a, x) >= q(0)
                && cross(c, x, b) >= q(0)
        } else {
            cross(a, b, x).is_zero() && (0..2).all(|i| (&x[i] - &a[i]) * (&x[i] - &b[i]) <= q(0))
        }
    }
    fn matches(&self, w: &DesignBoundaryRegion, e: &Edit, p: &Pick) -> bool {
        if let Some(at) = &p.at {
            if at[e.frame.axes[2]].clone() * q(e.frame.sign) != e.floor
                || !self.contains(&[at[e.frame.axes[0]].clone(), at[e.frame.axes[1]].clone()])
            {
                return false;
            }
        }
        p.faces.iter().any(|(op, role)| {
            if !owns(w, op) {
                return false;
            }
            // A subtractive tool's outward Cartesian normal points away
            // from the void. Check the named axis when supplied by the host.
            match role.as_str() {
                "bottom" | "top" => false,
                "side" => self.circle.is_some(),
                s if matches!(s, "+x" | "-x" | "+y" | "-y" | "+z" | "-z") => {
                    let axis = usize::from(s.as_bytes()[1] - b'x');
                    let sign = if s.starts_with('-') { q(1) } else { q(-1) };
                    self.circle.is_none()
                        && (0..2).any(|i| e.frame.axes[i] == axis && self.ends[0].1[i] == sign)
                }
                _ => p.at.is_some(),
            }
        })
    }
}

fn chain(
    body: &WideNurbsBody,
    e: &Edit,
    ids: &BTreeSet<usize>,
    p: &Pick,
) -> Result<(BTreeSet<usize>, BTreeSet<XY>)> {
    let axis = e.frame.axes[2];
    let bottom = format!(
        "{}{}",
        if e.frame.sign > 0 { "-" } else { "+" },
        ["x", "y", "z"][axis]
    );
    require(
        p.faces
            .iter()
            .filter(|(_, r)| r == &bottom || r == "bottom")
            .count()
            == 1,
        "expected the incident floor cap and a wall",
    )?;
    let (charts, _) = junction::charts(body, e)?;
    let mut at: BTreeMap<End, BTreeSet<usize>> = BTreeMap::new();
    let mut links = BTreeMap::new();
    let mut hit = BTreeSet::new();
    for &id in ids {
        let w = &body.boundary_regions[id];
        let r = &w.region;
        let parent = body
            .parents
            .iter()
            .find(|a| a.id == r.parent_id)
            .ok_or("unknown wall parent")?;
        let mut points = BTreeMap::<XY, XY>::new();
        for indices in charts[&r.parent_id].spans(r)? {
            let ctrl: Vec<_> = indices
                .iter()
                .map(|i| e.frame.xy(parent.controls[i * parent.shape[2]]))
                .collect();
            let span = Span::new(&ctrl)?;
            if span.matches(w, e, p) {
                hit.insert(id);
            }
            for (x, n) in span.ends {
                require(
                    points
                        .insert(x.clone(), n.clone())
                        .is_none_or(|old| old == n),
                    "sharp turn inside one design wall",
                )?;
                let key = (x, n);
                at.entry(key.clone()).or_default().insert(id);
                links.entry(id).or_insert_with(Vec::new).push(key);
            }
        }
    }
    let seed = *hit
        .first()
        .ok_or("named edge does not match a floor wall")?;
    let mut pending = vec![seed];
    let mut found = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if found.insert(id) {
            for k in &links[&id] {
                require(at[k].len() <= 2, "forked tangent edge")?;
                pending.extend(&at[k]);
            }
        }
    }
    require(
        hit.is_subset(&found) && (p.at.is_some() || &found == ids),
        "ambiguous floor edge witness",
    )?;
    let endpoints = found
        .iter()
        .flat_map(|i| links[i].iter().map(|(x, _)| x.clone()))
        .collect();
    Ok((found, endpoints))
}

/// Resolve each prefix on the original supported half-edges. Never run
/// an extrusion detector on an already rolled control lattice.
pub(in super::super) fn replay(
    body: &WideNurbsBody,
    edits: &[(Finish, Vec<Pick>)],
) -> Result<WideNurbsBody> {
    let mut selected = BTreeMap::new();
    let mut occupied = BTreeSet::new();
    let mut reference: Option<Edit> = None;
    let mut result = None;
    for (finish, picks) in edits {
        let mut requested = BTreeSet::new();
        let mut complete = None;
        let mut points = BTreeSet::new();
        for pick in picks {
            let name = floor(body, pick)?;
            let (e, _) = context(body, name, &finish.operation, finish.size)?;
            let ids = junction::walls(body, &e, name)?;
            let (group, ends) = chain(body, &e, &ids, pick)?;
            require(
                occupied.is_disjoint(&ends),
                "successive finishes meet on an already changed corner",
            )?;
            points.extend(ends);
            if group == ids && !finish.bevel {
                complete = Some(name);
            }
            requested.extend(group);
            if reference.as_ref().is_none_or(|prev| e.radius > prev.radius) {
                reference = Some(e);
            }
        }
        occupied.extend(points);
        require(!requested.is_empty(), "empty finish")?;
        for id in requested {
            require(
                selected.insert(id, finish.clone()).is_none(),
                "finish overlaps a previously treated chain",
            )?;
        }
        result = Some(
            if let Some(name) = complete.filter(|_| edits.len() == 1 && picks.len() == 1) {
                round_floor(body, name, &finish.operation, finish.size)?
            } else {
                junction::build(
                    body,
                    reference.as_ref().ok_or("empty selection")?,
                    &selected,
                )?
            },
        );
    }
    result.ok_or("no terminal finishes")
}
