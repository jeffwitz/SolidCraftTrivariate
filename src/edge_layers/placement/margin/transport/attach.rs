//! Reconnect each swept U to three consecutive strips. A cap can
//! meet a chart with either transverse axis reversed or interchanged.
use super::*;
type Region = BoundaryRegion;
fn face(p: &Parent, axis: usize, upper: bool) -> Region {
    Region {
        parent_id: p.id.clone(),
        axis,
        upper,
        domain: [unit(); 2],
    }
}
fn between(p: &Parent, k: usize, front: bool, cut: usize) -> Ratio {
    let rank = end(p.shape, k, front).abs_diff(cut);
    p.knots[k][p.degrees[k] + rank]
}
fn pair(a: Region, b: Region, mapping: [(usize, usize, bool); 2]) -> VolumeInterface {
    let [u, _] = tangents(a.axis);
    let [x, _] = tangents(b.axis);
    let [i, j] = if u == mapping[0].0 {
        mapping
    } else {
        [mapping[1], mapping[0]]
    };
    VolumeInterface {
        first: a,
        second: b,
        orientation: Orientation {
            swap: i.1 != x,
            flip_first: i.2,
            flip_second: j.2,
        },
    }
}

struct Work<'a> {
    source: &'a WideNurbsBody,
    faces: Vec<DesignBoundaryRegion>,
    origins: Vec<(usize, Option<Edge>)>,
    links: Vec<VolumeInterface>,
    ends: Map<(Slot, Point3), Vec<(Region, Landing)>>,
}
impl Work<'_> {
    fn record(&mut self, side: usize, patch: Region, edge: Option<Edge>) {
        let mut f = self.source.boundary_regions[side].clone();
        if let Some([a, b]) = edge {
            f.metadata = crate::json::object([]);
            f.feature = format!("contact/{a}/{b}");
        }
        f.region = patch;
        self.faces.push(f);
        self.origins.push((side, edge));
    }
    fn add(&mut self, s: Landing, src: &Patch, p: &Parent, b: &Parent) {
        let (k, l, u) = (s.axis, s.wall, s.along());
        let index = usize::from(k > u);
        let edge = 8 * s.id + (usize::from(s.front) << k) + (usize::from(s.upper) << l);
        for j in 0..3 {
            let mut strip = face(p, l, s.upper);
            let d = |t| between(p, k, s.front, t);
            strip.domain[index] = [d(j + s.front as usize), d(j + usize::from(!s.front))];
            let side = if j == 1 {
                pair(strip, face(b, l, !s.upper), [(u, u, false), (k, k, false)])
            } else {
                let flip = (j == 0) ^ (s.front == s.upper);
                pair(
                    strip,
                    face(b, k, s.front == (j == 0)),
                    [(u, u, false), (k, l, flip)],
                )
            };
            self.links.push(side);
        }
        self.faces[s.side].region.domain[index][s.front as usize] = between(p, k, s.front, 3);
        for contact in [true, false] {
            let mut part = face(b, l, s.upper);
            part.domain[index][usize::from(s.front != contact)] = Ratio::new(1, 2).unwrap();
            self.record(s.side, part, contact.then_some([edge, edge + 1]));
        }
        for top in [false, true] {
            let at = s.station(end(src.parent.shape, u, top), src.parent);
            self.ends
                .entry((s.slot, src.get(at).clone()))
                .or_default()
                .push((face(b, u, top), s));
        }
    }

    fn caps(&mut self, grid: &Grid) -> Result<()> {
        for ((slot, point), list) in std::mem::take(&mut self.ends) {
            match list.as_slice() {
                [(a, l), (b, r)] => {
                    self.links.push(pair(
                        a.clone(),
                        b.clone(),
                        [
                            (l.axis, r.axis, l.front != r.front),
                            (l.wall, r.wall, l.upper != r.upper),
                        ],
                    ));
                }
                [(a, s)] if slot.2.is_some() && grid.limits[0].contains(&point[0]) => {
                    let p = &self.source.parents[s.id];
                    let face = self
                        .source
                        .boundary_regions
                        .iter()
                        .position(|f| {
                            let r = &f.region;
                            p.id == r.parent_id
                                && r.axis == s.along()
                                && r.upper == a.upper
                                && r.domain == [unit(); 2]
                        })
                        .ok_or("missing exterior margin termination")?;
                    self.record(face, a.clone(), None);
                }
                _ => return Err("non-manifold projected margin end"),
            }
        }
        Ok(())
    }
}

pub(super) fn complete(
    src: &WideNurbsBody,
    charts: &[Patch],
    grid: &Grid,
    strips: &[Landing],
    mut parents: Vec<Parent>,
    links: Vec<VolumeInterface>,
) -> Result<Placement> {
    let mut reg = Work {
        source: src,
        faces: src.boundary_regions.clone(),
        origins: (0..src.boundary_regions.len()).map(|i| (i, None)).collect(),
        links,
        ends: Map::new(),
    };
    let mut owners = Map::new();
    let rails = grid
        .jobs
        .iter()
        .map(|(&slot, job)| Ok((slot, grid.rails(&job.treatment)?)))
        .collect::<Result<Map<_, _>>>()?;
    for &s in strips {
        let b = shape::sheet(&charts[s.id], grid, s, &rails[&s.slot])?;
        owners.insert(b.id.clone(), grid.jobs[&s.slot].treatment.owner);
        reg.add(s, &charts[s.id], &parents[s.id], &b);
        parents.push(b);
    }
    reg.caps(grid)?;
    Ok(Placement {
        owners,
        view: FittedView {
            body: WideNurbsBody {
                parents,
                boundary_regions: reg.faces,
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
