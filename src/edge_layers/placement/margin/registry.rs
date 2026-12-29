use super::*;

fn region(p: &Parent, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: p.id.clone(),
        axis,
        upper,
        domain: [unit(); 2],
    }
}
fn connect(first: BoundaryRegion, second: BoundaryRegion, flip: Option<usize>) -> VolumeInterface {
    VolumeInterface {
        first,
        second,
        orientation: Orientation {
            swap: false,
            flip_first: flip == Some(0),
            flip_second: flip == Some(1),
        },
    }
}
fn side(p: &Parent, axis: usize, upper: bool, start: usize, end: usize) -> Result<BoundaryRegion> {
    let n = (p.shape[3 - axis] - 1) as i128;
    let mut r = region(p, axis, upper);
    r.domain[1] = [Ratio::new(start as i128, n)?, Ratio::new(end as i128, n)?];
    Ok(r)
}

struct End<'a> {
    face: &'a BoundaryRegion,
    chart: &'a Chart,
}
impl End<'_> {
    fn stations(&self, a: usize) -> Vec<Q> {
        self.chart.rows[a + 1]
            .iter()
            .map(|r| r[if self.face.upper { r.len() - 1 } else { 0 }].clone())
            .collect()
    }
    fn segment(&self, a: usize) -> [Q; 2] {
        let cut = self.stations(a);
        self.face.domain[a].map(|t| &cut[0] + rational(t) * (cut.last().unwrap() - &cut[0]))
    }
    fn local(&self, a: usize, x: &Q) -> Result<Ratio> {
        let cut = self.stations(a);
        for (i, p) in cut.windows(2).enumerate() {
            if &p[0] <= x && x <= &p[1] {
                return parameter(
                    (fraction(i as i64, 1) + (x - &p[0]) / (&p[1] - &p[0]))
                        / fraction((cut.len() - 1) as i64, 1),
                );
            }
        }
        Err("unmatched margin station")
    }
    fn restrict(&self, y: &[Q], z: &[Q]) -> Result<BoundaryRegion> {
        let mut r = self.face.clone();
        for (a, seg) in [y, z].into_iter().enumerate() {
            r.domain[a] = [self.local(a, &seg[0])?, self.local(a, &seg[1])?];
        }
        Ok(r)
    }
}

/// Transfer only real interface windows. On either side of a partial
/// contact the same physical station can have a different knot fraction.
fn transfer(src: &WideNurbsBody, charts: &[Chart], out: &mut Vec<VolumeInterface>) -> Result<()> {
    let by_name: Map<_, _> = src.parents.iter().map(|p| &p.id).zip(charts).collect();
    for e in &src.interfaces {
        let o = e.orientation;
        if e.first.axis != 0 || e.second.axis != 0 || o.swap || o.flip_first || o.flip_second {
            return Err("unsupported margin seam");
        }
        let a = End {
            face: &e.first,
            chart: by_name[&e.first.parent_id],
        };
        let b = End {
            face: &e.second,
            chart: by_name[&e.second.parent_id],
        };
        let mut nodes = [Vec::new(), Vec::new()];
        for (k, v) in nodes.iter_mut().enumerate() {
            let segment = a.segment(k);
            if segment != b.segment(k) {
                return Err("noncoincident section seam");
            }
            let [lo, hi] = segment;
            v.extend(
                a.stations(k)
                    .into_iter()
                    .chain(b.stations(k))
                    .filter(|x| &lo < x && x < &hi),
            );
            v.extend([lo, hi]);
            v.sort();
            v.dedup();
        }
        for y in nodes[0].windows(2) {
            for z in nodes[1].windows(2) {
                out.push(connect(a.restrict(y, z)?, b.restrict(y, z)?, None))
            }
        }
    }
    Ok(())
}

#[derive(Default)]
struct Registry {
    regions: Vec<DesignBoundaryRegion>,
    origins: Vec<(usize, Option<Edge>)>,
    pending: Map<(usize, Point3), (BoundaryRegion, bool)>,
    links: Vec<VolumeInterface>,
}
impl Registry {
    fn record(
        &mut self,
        source: &WideNurbsBody,
        id: usize,
        face: BoundaryRegion,
        edge: Option<Edge>,
    ) {
        let mut patch = source.boundary_regions[id].clone();
        if let Some([a, b]) = edge {
            patch.metadata = crate::json::object([]);
            patch.feature = format!("contact/{a}/{b}");
        }
        patch.region = face;
        self.regions.push(patch);
        self.origins.push((id, edge));
    }
    fn add(
        &mut self,
        src: &WideNurbsBody,
        grid: &Grid,
        chart: &Chart,
        s: Strip,
        p: &Parent,
        q: &Parent,
    ) -> Result<()> {
        let k = s.depth;
        let l = 3 - k;
        let job = &grid.jobs[&s.slot];
        let seg = |i: usize| {
            let j = chart
                .cut(k, job.front, i)
                .min(chart.cut(k, job.front, i + 1));
            side(q, l, s.upper, j, j + 1)
        };
        let flip = job.front != s.upper;
        self.links.extend([
            connect(seg(0)?, region(p, k, job.front), flip.then_some(1)),
            connect(seg(1)?, region(p, l, !s.upper), None),
            connect(seg(2)?, region(p, k, !job.front), (!flip).then_some(1)),
        ]);
        let mut arc = region(p, l, s.upper);
        let mut wall = arc.clone();
        arc.domain[1][!job.front as usize] = Ratio::new(1, 2)?;
        wall.domain[1][job.front as usize] = Ratio::new(1, 2)?;
        let base = 8 * s.parent + (usize::from(job.front) << k) + (usize::from(s.upper) << l);
        self.record(src, s.region, arc, Some([base, base + 1]));
        self.record(src, s.region, wall, None);
        self.caps(src, grid, chart, s, p)
    }
    fn caps(
        &mut self,
        src: &WideNurbsBody,
        grid: &Grid,
        chart: &Chart,
        s: Strip,
        p: &Parent,
    ) -> Result<()> {
        let q = &src.parents[s.parent];
        let k = s.depth;
        let l = 3 - k;
        let job = &grid.jobs[&s.slot];
        for upper in [false, true] {
            let mut at = [0; 3];
            at[0] = usize::from(upper) * (q.shape[0] - 1);
            at[k] = chart.rank(k, job.front);
            at[l] = chart.rank(l, s.upper);
            let point = chart.xyz(at);
            let cap = region(p, 0, upper);
            if matches!(job.motion, Motion::Slide(_)) && point[0] == grid.limits[0][upper as usize]
            {
                let face = region(q, 0, upper);
                let j = src
                    .boundary_regions
                    .iter()
                    .position(|f| f.region == face)
                    .ok_or("missing terminal support")?;
                self.record(src, j, cap, None);
            } else if let Some((a, w)) = self.pending.remove(&(k, point.clone())) {
                self.links
                    .push(connect(a, cap, (s.upper != w).then_some(l - 1)));
            } else {
                self.pending.insert((k, point), (cap, s.upper));
            }
        }
        Ok(())
    }
}

pub(super) fn assemble(
    src: &WideNurbsBody,
    grid: &Grid,
    charts: &[Chart],
    strips: &[Strip],
) -> Result<Placement> {
    let mut owners = Map::new();
    let mut reg = Registry::default();
    let mut parents = vec![];
    for (i, p) in src.parents.iter().enumerate() {
        let local = strips.iter().filter(|s| s.parent == i).collect::<Vec<_>>();
        parents.push(grid.core(p, &charts[i], &local)?);
    }
    for &s in strips {
        let chart = &charts[s.parent];
        let p = grid.collar(&src.parents[s.parent], chart, s)?;
        owners.insert(p.id.clone(), grid.jobs[&s.slot].treatment.owner);
        reg.add(src, grid, chart, s, &p, &parents[s.parent])?;
        parents.push(p);
    }
    if !reg.pending.is_empty() {
        return Err("unmatched margin cap");
    }
    for (i, f) in src.boundary_regions.iter().enumerate() {
        let mut cuts = strips.iter().filter(|s| s.region == i);
        if let Some(first) = cuts.next() {
            let parent = &parents[first.parent];
            let n = parent.shape[first.depth] - 1;
            let mut range = [0, n];
            for strip in std::iter::once(first).chain(cuts) {
                if grid.jobs[&strip.slot].front {
                    range[1] = n - 3;
                } else {
                    range[0] = 3;
                }
            }
            if range[1] <= range[0] {
                return Err("intersecting opposite contacts");
            }
            reg.record(
                src,
                i,
                side(parent, f.region.axis, f.region.upper, range[0], range[1])?,
                None,
            );
        } else {
            reg.record(src, i, f.region.clone(), None);
        }
    }
    transfer(src, charts, &mut reg.links)?;
    Ok(Placement {
        owners,
        view: FittedView {
            body: WideNurbsBody {
                parents,
                boundary_regions: reg.regions,
                interfaces: reg.links,
                embedded_edges: vec![],
            },
            origins: reg.origins,
            corners: Map::new(),
            layers: 1,
            singular_vertices: vec![],
        },
    })
}
