//! Resolve persistent incident names first. The exact edge witness
//! disambiguates siblings. Only tangent spans propagate a seed.
use super::*;
use crate::exact::planar::{cross2, dot, orient};

#[derive(Clone)]
pub(in super::super) struct Pick {
    pub native: Option<(String, usize)>,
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
    if let Some((name, _)) = &p.native {
        return body
            .boundary_regions
            .iter()
            .find(|f| f.region.axis == 2 && f.region.upper && &f.feature == name)
            .map(|w| w.feature.as_str())
            .ok_or("missing selected floor");
    }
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
impl Span {
    fn new(ctrl: &[H]) -> Result<Self> {
        let last = ctrl.len() - 1;
        let n = oriented_normals(ctrl, last, &q(0), true)?;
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
                && orient(c, a, b).signum() * orient(c, a, x) >= q(0)
                && orient(c, a, b).signum() * orient(c, x, b) >= q(0)
        } else {
            orient(a, b, x).is_zero() && (0..2).all(|i| (&x[i] - &a[i]) * (&x[i] - &b[i]) <= q(0))
        }
    }
    fn matches(&self, id: usize, w: &DesignBoundaryRegion, e: &Edit, p: &Pick) -> bool {
        if let Some(at) = &p.at {
            if at[e.frame.axes[2]].clone() * q(e.frame.sign) != e.floor
                || !self.contains(&[at[e.frame.axes[0]].clone(), at[e.frame.axes[1]].clone()])
            {
                return false;
            }
        }
        if let Some((_, wall)) = &p.native {
            return id == *wall;
        }
        self.named(w, e, p)
    }
    fn named(&self, w: &DesignBoundaryRegion, e: &Edit, p: &Pick) -> bool {
        p.faces.iter().any(|(op, role)| {
            if !owns(w, op) {
                return false;
            }
            // A subtractive tool's outward Cartesian normal points away
            // from the void. Check the named axis when supplied by the host.
            match role.as_str() {
                "bottom" | "top" => false,
                "side" => self.circle.is_some(),
                name if name.starts_with("side:") => {
                    w.sketch_side(op, None, &name["side:".len()..])
                }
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

// Only an end of an isolated straight run can meet a previous planar cut.
// A tangent continuation, two ends on the same point or an arc is not a tip.
#[derive(Clone)]
struct Tip {
    normal: XY,
    first: bool,
}
type Ends = BTreeMap<XY, Option<Tip>>;

fn chain(
    body: &WideNurbsBody,
    e: &Edit,
    ids: &BTreeSet<usize>,
    p: &Pick,
    adjoining: bool,
) -> Result<(BTreeSet<usize>, Ends)> {
    let axis = e.frame.axes[2];
    let bottom = format!(
        "{}{}",
        if e.frame.sign > 0 { "-" } else { "+" },
        ["x", "y", "z"][axis]
    );
    require(
        p.native.is_some()
            || adjoining
            || p.faces
                .iter()
                .filter(|(_, r)| r == &bottom || r == "bottom")
                .count()
                == 1,
        "expected the incident floor cap and a wall",
    )?;
    let (charts, _) = junction::charts(body, e)?;
    let mut at: BTreeMap<End, BTreeSet<usize>> = BTreeMap::new();
    let mut links = BTreeMap::new();
    let mut straight = BTreeSet::new();
    let mut hit = BTreeSet::new();
    let mut curved = BTreeSet::new();
    let mut seeds = BTreeSet::new();
    let mut candidates = BTreeSet::new();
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
            if span.circle.is_some() {
                curved.insert(id);
            }
            if adjoining && span.circle.is_none() && p.native.is_none() {
                if span.named(w, e, p) {
                    seeds.insert(id);
                }
                if let Some(x) = &p.at {
                    if e.floor == &x[e.frame.axes[2]] * q(e.frame.sign)
                        && span.contains(&[x[e.frame.axes[0]].clone(), x[e.frame.axes[1]].clone()])
                    {
                        candidates.insert(id);
                    }
                }
            }
            if span.matches(id, w, e, p) {
                hit.insert(id);
            }
            for (i, (x, n)) in span.ends.into_iter().enumerate() {
                if span.circle.is_none() {
                    straight.insert((id, x.clone(), i == 0));
                }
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
    // SolidCraft may name the straight merged wall after one of its
    // generators. Follow only shared endpoints with the same exact
    // normal, never a disjoint collinear segment or a turning arc.
    if hit.is_empty() && adjoining {
        seeds.retain(|i| !curved.contains(i));
        let mut pending = Vec::from_iter(seeds.iter().copied());
        while let Some(id) = pending.pop() {
            for k in &links[&id] {
                for &j in &at[k] {
                    if !curved.contains(&j) && seeds.insert(j) {
                        pending.push(j)
                    }
                }
            }
        }
        hit.extend(candidates.intersection(&seeds));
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
    let mut endpoints = Ends::new();
    for &id in &found {
        for (x, n) in &links[&id] {
            let tip = [true, false]
                .into_iter()
                .find(|&first| straight.contains(&(id, x.clone(), first)))
                .map(|first| Tip {
                    normal: n.clone(),
                    first,
                });
            endpoints
                .entry(x.clone())
                .and_modify(|t| *t = None)
                .or_insert(tip);
        }
    }
    Ok((found, endpoints))
}

// Keep the physical setback of the earlier plane. Following a round can
// roll into the upright edge even for two identical radii.
fn incident(
    x: &XY,
    old: &(Finish, Option<Tip>),
    tip: &Option<Tip>,
    f: &Finish,
    p: &Pick,
    e: &Edit,
    floor: &str,
    turn: &mut Option<super::rolling::Corner>,
) -> Result<()> {
    let (a, b) = match (&old.1, tip) {
        (Some(a), Some(b)) if a.first != b.first => (a, b),
        _ => return Err("expected two terminating straight edges"),
    };
    let (u, v) = (&a.normal, &b.normal);
    let det = cross2(u, v);
    require(
        dot(u, v).is_zero() && det.is_positive() != a.first,
        "expected a convex right angle in the recess",
    )?;
    if !old.0.bevel {
        require(turn.is_none(), "multiple upright propagations meet")?;
        *turn = Some(super::rolling::Corner {
            origin: x.clone(),
            axes: [u.clone(), v.clone()],
            ops: [old.0.clone(), f.clone()],
            floor: floor.to_owned(),
        });
    }
    let size = rational(old.0.size);
    require(
        size >= rational(f.size),
        "later finish exceeds the incident setback",
    )?;
    let at = p.at.as_ref().ok_or("missing surviving edge witness")?;
    let delta = std::array::from_fn(|i| &at[e.frame.axes[i]] - &x[i]);
    require(
        dot(&delta, u) > size,
        "witness removed by earlier treatment",
    )
}

/// Resolve each prefix on the original supported half-edges. Never run
/// an extrusion detector on an already rolled control lattice.
pub(in super::super) fn replay(
    body: &WideNurbsBody,
    edits: &[(Finish, Vec<Pick>)],
    vertex: bool,
    previous: Option<&WideNurbsBody>,
) -> Result<WideNurbsBody> {
    let mut selected = BTreeMap::new();
    let mut occupied = BTreeMap::new();
    let mut shared = false;
    let mut turn = None;
    let mut reference: Option<Edit> = None;
    let mut result = None;
    for (i, (finish, picks)) in edits.iter().enumerate() {
        if i + 1 == edits.len() && previous.is_some() && result.as_ref() != previous {
            return Err("stale rolling prefix or modified operand");
        }
        let mut requested = BTreeSet::new();
        let mut complete = None;
        let mut points = BTreeMap::new();
        for pick in picks {
            let name = floor(body, pick)?;
            let (e, _) = context(body, name, &finish.operation, finish.size)?;
            let ids = junction::walls(body, &e, name)?;
            let (group, ends) = chain(body, &e, &ids, pick, false)?;
            for (x, tip) in ends {
                if let Some(old) = occupied.get(&x) {
                    incident(&x, old, &tip, finish, pick, &e, name, &mut turn)?;
                    shared = true;
                }
                points
                    .entry(x)
                    .and_modify(|v: &mut (Finish, Option<Tip>)| v.1 = None)
                    .or_insert((finish.clone(), tip));
            }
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
        if vertex && turn.is_none() {
            // A simultaneous vertex has no single-chain intermediate solid.
            continue;
        }
        result = Some(if let Some(corner) = &turn {
            super::rolling::build(
                body,
                reference.as_ref().ok_or("missing edit")?,
                corner,
                &selected,
            )?
        } else if let Some(name) = complete.filter(|_| edits.len() == 1 && picks.len() == 1) {
            round_floor(body, name, &finish.operation, finish.size)?
        } else {
            junction::assemble(
                body,
                reference.as_ref().ok_or("empty selection")?,
                &selected,
                shared,
            )?
        });
    }
    if vertex && turn.is_none() {
        return Err("the two chains do not meet at an upright edge");
    }
    result.ok_or("no terminal finishes")
}

/// Reuse the same incidence graph, geometric checks and rolling maps as the
/// named host route. The wall is identified by its explicit boundary record.
/// A vertex is one operation. An ordered continuation has distinct identities.
pub(crate) fn native(
    body: &WideNurbsBody,
    name: &str,
    steps: &[crate::edge_ops::rolling::Stroke<'_>],
    vertex: bool,
    previous: Option<&WideNurbsBody>,
) -> Result<WideNurbsBody> {
    require(
        !steps.is_empty()
            && (!vertex || steps.len() == 2)
            && steps.len() <= body.boundary_regions.len(),
        "invalid rolling sequence length",
    )?;
    let mut ids = BTreeSet::new();
    let mut edits = Vec::new();
    for step in steps {
        require(
            !step.operation.trim().is_empty()
                && !step.operation.chars().any(char::is_control)
                && (vertex || ids.insert(step.operation)),
            "missing or repeated operation",
        )?;
        let pick = Pick {
            native: Some((name.into(), step.seed.wall)),
            owners: BTreeSet::new(),
            faces: vec![],
            at: Some(step.seed.at.map(rational)),
        };
        let finish = Finish {
            operation: step.operation.into(),
            size: step.radius,
            bevel: false,
        };
        edits.push((finish, vec![pick]));
    }
    replay(body, &edits, vertex, previous)
}

// Connect only exposed caps at the selected physical level. Sharing a
// vertex or an operation name cannot join two disconnected floors.
fn connected_cap(
    body: &WideNurbsBody,
    frame: Frame,
    pick: &Pick,
) -> Result<(String, String, BTreeSet<String>)> {
    let d = frame.axes[2];
    let level = &pick.at.as_ref().ok_or("missing cap witness")?[d] * q(frame.sign);
    let plus = format!(
        "{}{}",
        if frame.sign > 0 { "+" } else { "-" },
        ["x", "y", "z"][d]
    );
    let minus = format!(
        "{}{}",
        if frame.sign > 0 { "-" } else { "+" },
        ["x", "y", "z"][d]
    );
    require(
        pick.faces
            .iter()
            .filter(|(_, r)| r == &plus || r == &minus)
            .count()
            == 1
            && pick.faces.iter().all(|(_, r)| {
                matches!(r.as_str(), "side" | "+x" | "-x" | "+y" | "-y" | "+z" | "-z")
            }),
        "expected a signed cap and a named wall",
    )?;
    let mut caps = BTreeSet::new();
    let mut seeds = BTreeMap::new();
    for w in &body.boundary_regions {
        let r = &w.region;
        if r.axis != 2 || !r.upper {
            continue;
        }
        let v = body.parent(&r.parent_id)?;
        if frame.heights(v)?[1] != level {
            continue;
        }
        caps.insert(r.parent_id.clone());
        let role = w.lineage.field("role").and_then(Json::text)?;
        if pick.faces.iter().any(|(op, name)| {
            owns(w, op)
                && ((name == &plus && role == "cap_end")
                    || (name == &minus && role == "pocket_floor"))
        }) {
            seeds.insert(r.parent_id.clone(), w.feature.clone());
        }
    }
    let (parent, feature) = seeds.first_key_value().ok_or("unresolved named cap")?;
    let mut group = BTreeSet::from([parent.clone()]);
    loop {
        let n = group.len();
        for j in &body.interfaces {
            if j.first.axis == 2
                || j.second.axis == 2
                || j.first.domain[1][1] != Ratio::one()
                || j.second.domain[1][1] != Ratio::one()
            {
                continue;
            }
            let (a, b) = (&j.first.parent_id, &j.second.parent_id);
            if caps.contains(a) && caps.contains(b) && (group.contains(a) || group.contains(b)) {
                group.insert(a.clone());
                group.insert(b.clone());
            }
        }
        if n == group.len() {
            break;
        }
    }
    require(
        seeds.keys().all(|id| group.contains(id)),
        "disconnected cap owners",
    )?;
    Ok((parent.clone(), feature.clone(), group))
}

/// A single finish can bridge coplanar cap owners, or a stock cap
/// and an additive wall. Resolve both names before reconstructing.
pub(in super::super) fn connected(
    body: &WideNurbsBody,
    finish: &Finish,
    picks: &[Pick],
) -> Result<WideNurbsBody> {
    let frame = Frame::new(body.parents.first().ok_or("empty operand")?)?;
    let first = picks.first().ok_or("no selected edge")?;
    let (id, feature, group) = connected_cap(body, frame, first)?;
    let (e, heights) = level_context(body, &feature, &finish.operation, finish.size, Some(&id))?;
    let compound = body.boundary_regions.iter().any(|w| {
        w.region.axis == 2
            && w.region.upper
            && group.contains(&w.region.parent_id)
            && w.feature != feature
    });
    let extra_height = heights.values().any(|h| h[1] != e.top && h[1] != e.floor);
    require(
        compound || extra_height || picks.iter().any(|p| p.owners.len() > 1),
        "expected a compound operand",
    )?;
    let ids = junction::walls_at(body, &e, &group)?;
    let mut selected = BTreeMap::new();
    for pick in picks {
        require(
            connected_cap(body, frame, pick)?.2 == group,
            "different selected cap",
        )?;
        let (walls, _) = chain(body, &e, &ids, pick, true)?;
        for w in walls {
            let r = &body.boundary_regions[w].region;
            require(heights[&r.parent_id][1] == e.top, "expected one wall top")?;
            require(
                selected.insert(w, finish.clone()).is_none(),
                "repeated tangent chain",
            )?;
        }
    }
    junction::assemble(body, &e, &selected, false)
}
