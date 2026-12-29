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
    ) -> Result<()> {
        let q = &src.parents[s.parent];
        let k = s.depth;
        let l = 3 - k;
        let job = &grid.jobs[&k];
        let seg = |i: usize| {
            let mut r = region(q, l, s.upper);
            let j = if job.front { 3 - i } else { i };
            r.domain[1] = [Ratio::new(j as i128, 4)?, Ratio::new((j + 1) as i128, 4)?];
            Ok(r)
        };
        let flip = job.front != s.upper;
        self.links.extend([
            connect(seg(0)?, region(p, k, job.front), flip.then_some(1)),
            connect(seg(1)?, region(p, l, !s.upper), None),
            connect(seg(2)?, region(p, k, !job.front), (!flip).then_some(1)),
        ]);
        self.record(src, s.region, seg(3)?, None);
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
        let job = &grid.jobs[&k];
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
    kind: Finish,
) -> Result<FittedView> {
    let mut reg = Registry::default();
    let mut parents = vec![];
    for (i, p) in src.parents.iter().enumerate() {
        let local = strips.iter().filter(|s| s.parent == i).collect::<Vec<_>>();
        parents.push(grid.core(p, &charts[i], &local)?);
    }
    for &s in strips {
        let chart = &charts[s.parent];
        let p = grid.collar(&src.parents[s.parent], chart, s, kind)?;
        reg.add(src, grid, chart, s, &p)?;
        parents.push(p);
    }
    if !reg.pending.is_empty() {
        return Err("unmatched margin cap");
    }
    for (i, f) in src.boundary_regions.iter().enumerate() {
        if !strips.iter().any(|s| s.region == i) {
            reg.record(src, i, f.region.clone(), None);
        }
    }
    transfer(src, charts, &mut reg.links)?;
    Ok(FittedView {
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
    })
}
