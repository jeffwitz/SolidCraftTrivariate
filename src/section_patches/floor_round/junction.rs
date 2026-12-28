//! Close a floor by solving for ONE offset on both sides of each trace.
//! The low cap stays planar. The adjacent tall strips carry the whole
//! profile. A sloping interior section keeps the contact regular away
//! from isolated re-entrant vertices.
use super::*;
use crate::{
    exact::{
        affine_constraints::{Row, System},
        spline,
    },
    nurbs_interface::BoundaryRegion,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Finish {
    pub operation: String,
    pub size: Ratio,
    pub bevel: bool,
}

pub(super) struct Chart<'a> {
    p: &'a Parent,
    start: usize,
    tall: bool,
}

impl Chart<'_> {
    fn edge(&self, r: &BoundaryRegion) -> Result<Vec<usize>> {
        require(r.axis < 2, "expected vertical trace")?;
        let mut ids = Side {
            axis: r.axis,
            upper: r.upper,
        }
        .indices(self.p, self.tall);
        ids.sort_unstable();
        Ok(ids)
    }
    fn trace(&self, r: &BoundaryRegion, t: &Q) -> Result<Row> {
        let a = 1 - r.axis;
        let [l, h] = r.domain[0].map(rational);
        let knots: Vec<_> = self.p.knots[a].iter().copied().map(rational).collect();
        let (values, _) = spline::basis(self.p.degrees[a], &knots, &(&l + (h - &l) * t))
            .map_err(|_| "invalid boundary coordinates")?;
        let mut row = Row::new();
        for (i, v) in self.edge(r)?.into_iter().zip(values) {
            if !v.is_zero() {
                row.insert(
                    self.start + i,
                    v * q(self.p.controls[i * self.p.shape[2]][3]),
                );
            }
        }
        let total: Q = row.values().sum();
        require(total.is_positive(), "nonpositive trace weight")?;
        for w in row.values_mut() {
            *w /= &total;
        }
        Ok(row)
    }
    pub(super) fn spans(&self, r: &BoundaryRegion) -> Result<Vec<Vec<usize>>> {
        let a = 1 - r.axis;
        let p = self.p.degrees[a];
        let k = &self.p.knots[a];
        let ids = self.edge(r)?;
        let mut spans = Vec::new();
        let [l, h] = r.domain[0].map(rational);
        require((1..=2).contains(&p), "unsupported contour degree")?;
        for i in p..ids.len() {
            let (x, y) = (rational(k[i]), rational(k[i + 1]));
            if x >= h || y <= l || x == y {
                continue;
            }
            require(
                x >= l && y <= h && (p == 1 || (k[i] == k[i - 1] && k[i + 1] == k[i + 2])),
                "split the design wall into Bezier spans first",
            )?;
            let mut s = ids[i - p..=i].to_vec();
            if (r.axis == 0) ^ r.upper ^ self.tall {
                s.reverse()
            }
            spans.push(s);
        }
        require(!spans.is_empty(), "empty wall")?;
        Ok(spans)
    }
}

#[derive(Default)]
struct Plan {
    // Floor and middle meridian displacements, in plane.
    xy: System<2>,
    rim: System<1>,
    rise: System<2>,
}

impl Plan {
    fn join(&mut self, c: &BTreeMap<String, Chart>, body: &WideNurbsBody) -> Result<()> {
        for j in &body.interfaces {
            let (a, b) = (&j.first, &j.second);
            require(
                a.axis < 2 && b.axis < 2 && !j.orientation.swap && !j.orientation.flip_second,
                "unsupported floor incidence",
            )?;
            let (p, r) = (&c[&a.parent_id], &c[&b.parent_id]);
            // Trace equations only propose coefficients. The exact interface
            // comparison on the final body checks the entire common refinement.
            let mut cuts = BTreeSet::from([q(0), q(1)]);
            for (s, f, rev) in [(p, a, false), (r, b, j.orientation.flip_first)] {
                let [l, h] = f.domain[0].map(rational);
                for x in s.p.knots[1 - f.axis].iter().copied().map(rational) {
                    if x > l && x < h {
                        let t = (x - &l) / (&h - &l);
                        cuts.insert(if rev { q(1) - t } else { t });
                    }
                }
            }
            for w in Vec::from_iter(cuts).windows(2) {
                for i in 0..=4 {
                    let t = &w[0] + (&w[1] - &w[0]) * q(i) / q(4);
                    let u = if j.orientation.flip_first {
                        q(1) - &t
                    } else {
                        t.clone()
                    };
                    let mut row = p.trace(a, &t)?;
                    for (id, v) in r.trace(b, &u)? {
                        *row.entry(id).or_default() -= v;
                    }
                    for d in 0..2 {
                        self.xy.impose(
                            row.iter().map(|(&k, x)| (2 * k + d, x.clone())).collect(),
                            [q(0), q(0)],
                        )?;
                    }
                    if p.tall && r.tall {
                        self.rim.impose(row.clone(), [q(0)])?;
                        self.rise.impose(row, [q(0), q(0)])?;
                    }
                }
            }
        }
        Ok(())
    }

    fn wall(
        &mut self,
        e: &Edit,
        c: &Chart,
        r: &BoundaryRegion,
        finish: Option<&Finish>,
        cuts: &Cuts,
    ) -> Result<()> {
        let size = finish.map_or_else(|| q(0), |f| (rational(f.size) - &cuts.at).max(q(0)));
        let bevel = finish.is_some_and(|f| f.bevel);
        for ids in c.spans(r)? {
            let ctrl: Vec<_> = ids
                .iter()
                .map(|&i| e.frame.xy(c.p.controls[i * c.p.shape[2]]))
                .collect();
            let d = oriented_normals(&ctrl, ctrl.len() - 1, &size, true)?;
            let dirs: Vec<XY> = d
                .iter()
                .zip(&ctrl)
                .map(|(n, h)| n.clone().map(|x| x / &h[2]))
                .collect();
            let line = dirs.iter().all(|n| n == &dirs[0]);
            for ((i, normal), h) in ids.into_iter().zip(dirs).zip(&ctrl) {
                let k = c.start + i;
                let unit = Row::from([(k, q(1))]);
                self.rim.impose(unit.clone(), [q(1)])?;
                let rise = cuts.first.as_ref().unwrap_or(&size);
                let base = cuts.first.as_ref().unwrap_or(&e.radius);
                let meets_round = bevel && cuts.rounds.contains(&affine(h));
                require(
                    !meets_round || line,
                    "round termination requires a straight bevel",
                )?;
                let heights = if bevel && !meets_round {
                    rise / q(2)
                } else {
                    q(0)
                };
                if finish.is_some() {
                    self.rise
                        .impose(unit, [&heights - base / q(2), rise - base])?;
                }
                let shift = |v: Q| {
                    [
                        &v * &size,
                        if bevel { v * (&size - &heights) } else { q(0) },
                    ]
                };
                if line {
                    self.xy.impose(
                        Row::from([(2 * k, normal[0].clone()), (2 * k + 1, normal[1].clone())]),
                        shift(q(1)),
                    )?;
                } else {
                    for (j, v) in normal.into_iter().enumerate() {
                        self.xy.impose(Row::from([(2 * k + j, q(1))]), shift(v))?;
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) fn charts<'a>(
    body: &'a WideNurbsBody,
    e: &Edit,
) -> Result<(BTreeMap<String, Chart<'a>>, usize)> {
    let mut c = BTreeMap::new();
    let mut start = 0;
    for p in &body.parents {
        let h = e.frame.heights(p)?;
        require(
            h[0] == e.base && (h[1] == e.floor || h[1] > &e.floor + &e.radius),
            "inconsistent floor levels",
        )?;
        c.insert(
            p.id.clone(),
            Chart {
                p,
                start: 0,
                tall: h[1] != e.floor,
            },
        );
    }
    for a in c.values_mut() {
        a.start = start;
        start += a.p.shape[0] * a.p.shape[1];
    }
    Ok((c, start))
}

fn roll(
    c: &Chart,
    e: &Edit,
    xy: &[[Q; 2]],
    rim: &[[Q; 1]],
    rise: &[[Q; 2]],
    layers: &[Layer],
) -> Result<Parent> {
    let p = c.p;
    let (mut degrees, mut shape, mut knots) = (p.degrees, p.shape, p.knots.clone());
    let height = e.frame.heights(p)?[1].clone();
    let fraction =
        |z: &Q| stored_ratio((z - &e.base) / (&height - &e.base)).map_err(|_| "station overflow");
    if c.tall {
        degrees[2] = 2;
        shape[2] = 5 + 2 * layers.len();
        knots[2] = vec![Ratio::zero(); 3];
        knots[2].extend([fraction(&e.floor)?; 2]);
        for layer in layers {
            knots[2].extend([fraction(&(&e.floor + &layer.height))?; 2]);
        }
        knots[2].extend([Ratio::one(); 3]);
    }
    let drop = e.radius.clone().min((&e.floor - &e.base) / q(2));
    let mut net = vec![];
    for (i, row) in p.controls.chunks_exact(p.shape[2]).enumerate() {
        let k = c.start + i;
        let h = e.frame.xy(row[0]);
        let moved = |j: usize, z: &Q| {
            let mut a = h.clone();
            for d in 0..2 {
                a[d] += &xy[2 * k + d][j] * &h[2];
            }
            e.frame.point(&a, z)
        };
        let base = e.frame.point(&h, &e.base);
        if c.tall {
            let foot = moved(0, &(&e.floor - &drop * (q(1) - &rim[k][0])));
            let mid = moved(1, &(&e.floor + &layers[0].height / q(2) + &rise[k][0]));
            let top = times(&e.frame.point(&h, &height), 2);
            let mut last = mid.clone();
            net.extend([base.clone(), blend(&base, &foot), foot, mid]);
            for (j, layer) in layers.iter().enumerate() {
                let z = if j == 0 {
                    &e.floor + &layer.height + &rise[k][1]
                } else {
                    &e.floor + &layer.height
                };
                let mut a = h.clone();
                if let Some(step) = &layer.offset {
                    for d in 0..2 {
                        a[d] += &step[2 * k + d][0] * &h[2];
                    }
                }
                let end = times(&e.frame.point(&a, &z), 2);
                if j > 0 {
                    net.push(blend(&last, &end));
                }
                net.push(end.clone());
                last = end;
            }
            net.extend([blend(&last, &top), top]);
        } else {
            let foot = moved(0, &e.floor);
            for &t in &knots[2][1..=p.shape[2]] {
                let t = rational(t);
                net.push(std::array::from_fn(|j| {
                    &base[j] + &t * (&foot[j] - &base[j])
                }));
            }
        }
    }
    Parent::from_exact(p.id.clone(), degrees, knots, shape, &net)
        .map_err(|_| "junction storage overflow")
}

pub(super) fn walls(body: &WideNurbsBody, e: &Edit, floor: &str) -> Result<BTreeSet<usize>> {
    let selected = body
        .boundary_regions
        .iter()
        .filter(|w| w.feature == floor && w.region.axis == 2 && w.region.upper)
        .map(|w| w.region.parent_id.clone())
        .collect();
    walls_at(body, e, &selected)
}
pub(super) fn walls_at(
    body: &WideNurbsBody,
    e: &Edit,
    selected: &BTreeSet<String>,
) -> Result<BTreeSet<usize>> {
    let mut ids = BTreeSet::new();
    for a in &body.interfaces {
        for (lo, hi) in [(&a.first, &a.second), (&a.second, &a.first)] {
            if !selected.contains(&lo.parent_id) {
                continue;
            }
            if hi.domain[1] != [Ratio::zero(), e.contact] {
                continue;
            }
            for (id, w) in body.boundary_regions.iter().enumerate() {
                let r = &w.region;
                if r.parent_id == hi.parent_id
                    && r.axis == hi.axis
                    && r.upper == hi.upper
                    && r.domain[1] == [e.contact, Ratio::one()]
                    && rational(r.domain[0][0]) < rational(hi.domain[0][1])
                    && rational(r.domain[0][1]) > rational(hi.domain[0][0])
                {
                    ids.insert(id);
                }
            }
        }
    }
    require(!ids.is_empty(), "no incident floor wall")?;
    Ok(ids)
}

// A free straight span between two round ends would inherit zero
// vertical speed along its entire foot. Give its middle an independent
// rise. The knot is inside a parent, never a new CAD interface.
fn separate_stops(
    body: &WideNurbsBody,
    e: &Edit,
    selected: &BTreeMap<usize, Finish>,
) -> Result<WideNurbsBody> {
    let (charts, _) = charts(body, e)?;
    let mut ends = BTreeSet::new();
    let mut free = Vec::new();
    for (id, w) in body.boundary_regions.iter().enumerate() {
        let r = &w.region;
        if r.axis >= 2 || r.domain[1] != [e.contact, Ratio::one()] {
            continue;
        }
        let a = &charts[&r.parent_id];
        if !a.tall {
            continue;
        }
        let axis = 1 - r.axis;
        for span in a.spans(r)? {
            let xy = |i: usize| affine(&e.frame.xy(a.p.controls[i * a.p.shape[2]]));
            let points = [xy(span[0]), xy(span[span.len() - 1])];
            if let Some(f) = selected.get(&id) {
                if !f.bevel {
                    ends.extend(points);
                }
            } else {
                let [lo, hi] = [span[0], span[span.len() - 1]].map(|i| {
                    let ix = if axis == 0 {
                        i / a.p.shape[1]
                    } else {
                        i % a.p.shape[1]
                    };
                    rational(a.p.knots[axis][ix + a.p.degrees[axis]])
                });
                free.push((r.parent_id.clone(), axis, (lo + hi) / q(2), points));
            }
        }
    }
    let mut out = body.clone();
    for (id, axis, t, points) in free {
        if points.iter().all(|x| ends.contains(x)) {
            let p = out
                .parents
                .iter_mut()
                .find(|p| p.id == id)
                .ok_or("missing stop parent")?;
            let k = stored_ratio(t).map_err(|_| "stop knot overflow")?;
            if !p.knots[axis].contains(&k) {
                *p = p
                    .insert_knot(axis, k, p.degrees[axis])
                    .map_err(|_| "cannot separate rounded ends")?;
            }
        }
    }
    Ok(out)
}

// Each incident plane has inset max(distance - h, 0). Synchronize the
// physical heights at which these slopes change. Only the lowest band
// can contain a round. Its neighbor uses the same height controls there.
struct Cuts {
    first: Option<Q>,
    rounds: BTreeSet<XY>,
    at: Q,
}
struct Layer {
    height: Q,
    knot: Ratio,
    offset: Option<Vec<[Q; 2]>>,
}
fn stations(e: &Edit, selected: &BTreeMap<usize, Finish>, shared: bool) -> Result<Vec<Layer>> {
    let steps: BTreeSet<_> = if shared {
        selected.values().map(|f| rational(f.size)).collect()
    } else {
        BTreeSet::from([e.radius.clone()])
    };
    let first = steps.first().ok_or("missing finish size")?;
    require(
        !shared
            || selected
                .values()
                .all(|f| f.bevel || rational(f.size) == *first),
        "incident rounds require one common lowest band",
    )?;
    steps
        .into_iter()
        .map(|height| {
            let knot = stored_ratio((&e.floor + &height - &e.base) / (&e.top - &e.base))
                .map_err(|_| "station overflow")?;
            Ok(Layer {
                height,
                knot,
                offset: None,
            })
        })
        .collect()
}
fn constraints(
    body: &WideNurbsBody,
    e: &Edit,
    c: &BTreeMap<String, Chart>,
    selected: &BTreeMap<usize, Finish>,
    cuts: &Cuts,
) -> Result<Plan> {
    let mut plan = Plan::default();
    for (id, w) in body.boundary_regions.iter().enumerate() {
        let r = &w.region;
        if r.axis == 2 {
            continue;
        }
        let a = &c[&r.parent_id];
        if a.tall && r.domain[1] == [e.contact, Ratio::one()] {
            plan.wall(e, a, r, selected.get(&id), cuts)?;
        } else {
            // The exterior and through walls must stay fixed.
            for ids in a.spans(r)? {
                for i in ids {
                    for d in 0..2 {
                        plan.xy
                            .impose(Row::from([(2 * (a.start + i) + d, q(1))]), [q(0), q(0)])?;
                    }
                }
            }
        }
    }
    plan.join(c, body)?;
    Ok(plan)
}

fn bands(
    body: &WideNurbsBody,
    e: &Edit,
    c: &BTreeMap<String, Chart>,
    selected: &BTreeMap<usize, Finish>,
    size: usize,
    shared: bool,
) -> Result<(Plan, Vec<Layer>)> {
    let mut layers = stations(e, selected, shared)?;
    let mut cuts = Cuts {
        first: shared.then(|| layers[0].height.clone()),
        rounds: BTreeSet::new(),
        at: q(0),
    };
    if shared {
        for (&id, f) in selected {
            if f.bevel {
                continue;
            }
            let r = &body.boundary_regions[id].region;
            let a = &c[&r.parent_id];
            for i in a.spans(r)?.into_iter().flatten() {
                cuts.rounds
                    .insert(affine(&e.frame.xy(a.p.controls[i * a.p.shape[2]])));
            }
        }
    }
    let plan = constraints(body, e, c, selected, &cuts)?;
    for layer in &mut layers {
        if layer.height == e.radius {
            break;
        }
        cuts.at = layer.height.clone();
        let step = constraints(body, e, c, selected, &cuts)?;
        layer.offset = Some(step.xy.solve(2 * size));
    }
    Ok((plan, layers))
}

pub(super) fn build(
    body: &WideNurbsBody,
    e: &Edit,
    selected: &BTreeMap<usize, Finish>,
) -> Result<WideNurbsBody> {
    assemble(body, e, selected, false)
}
pub(super) fn assemble(
    body: &WideNurbsBody,
    e: &Edit,
    selected: &BTreeMap<usize, Finish>,
    shared: bool,
) -> Result<WideNurbsBody> {
    require(!selected.is_empty(), "no selected wall")?;
    let refined = separate_stops(body, e, selected)?;
    let body = &refined;
    let (c, size) = charts(body, e)?;
    let (plan, layers) = bands(body, e, &c, selected, size, shared)?;
    let mut out = body.clone();
    let mut extra = vec![];
    for (id, w) in out.boundary_regions.iter_mut().enumerate() {
        let r = &w.region;
        if r.axis == 2 {
            continue;
        }
        let a = &c[&r.parent_id];
        if a.tall && r.domain[1] == [e.contact, Ratio::one()] {
            if let Some(s) = selected.get(&id) {
                let mut piece = w.clone();
                let end = if shared {
                    layers
                        .iter()
                        .find(|l| l.height == rational(s.size))
                        .ok_or("no station")?
                        .knot
                } else {
                    e.end
                };
                piece.region.domain[1][1] = end;
                w.region.domain[1][0] = end;
                let role = if s.bevel {
                    "floor_chamfer"
                } else {
                    "floor_round"
                };
                piece.lineage = object([
                    ("operation_id", Json::String(s.operation.clone())),
                    ("role", Json::String(role.into())),
                ]);
                piece.feature = format!("feature/{}/{}", s.operation, role.replace('_', "-"));
                piece.metadata = object([("source_face", Json::String(w.feature.clone()))]);
                extra.push(piece);
            }
        }
    }
    require(
        extra.len() == selected.len(),
        "unknown or incomplete floor support",
    )?;
    let xy = plan.xy.solve(2 * size);
    let rim = plan.rim.solve(size);
    let rise = plan.rise.solve(size);
    for p in &mut out.parents {
        *p = roll(&c[&p.id], e, &xy, &rim, &rise, &layers)?;
    }
    out.boundary_regions.extend(extra);
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    jacobian3::certify_vertex_spans(&out)?;
    Ok(out)
}
