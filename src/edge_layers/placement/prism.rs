//! Finite closure for a prismatic strip with partial wall contacts.
//! Transport a station only across its actual interface, never through
//! the opposite edge. This breaks cycles of shrinking affine images.
//! Inner spokes belong to the analysis view. The complete external
//! support nets and the usual placement certificates still apply.
use super::super::native::identify;
use super::*;
use crate::{
    bracket::BezierBlock,
    exact::vector::Coefficient,
    nurbs_body::{restricted_controls, transport, TensorBody},
    nurbs_volume::{stored_ratio, TensorParent},
};
use support::Tube;

mod counts;
type Cuts = [Set<Q>; 4];
type Surface = (usize, Point3, Option<Tube>);
type Wall = (usize, usize, Option<Surface>);

fn events<C: Coefficient>(source: &TensorBody<C>, budget: usize) -> Result<Vec<Cuts>> {
    let mut cuts: Vec<Cuts> = Vec::new();
    let mut names = Map::new();
    for (i, p) in source.parents.iter().enumerate() {
        if p.degrees[2] != 1
            || p.domain().map_err(|_| "invalid prism")? != [[Ratio::zero(), Ratio::one()]; 3]
        {
            return Err("unavailable prism direction");
        }
        names.insert(&p.id, i);
        cuts.push(from_fn(|j| {
            p.knots[1 - j / 2].iter().copied().map(rational).collect()
        }));
    }
    let full = [Ratio::zero(), Ratio::one()];
    let regions = source
        .boundary_regions
        .iter()
        .map(|r| &r.region)
        .chain(source.interfaces.iter().flat_map(|i| [&i.first, &i.second]));
    for r in regions {
        if r.axis == 2 {
            if r.domain != [full; 2] {
                return Err("split terminal face");
            }
        } else {
            if r.domain[1] != full {
                return Err("split generator");
            }
            cuts[names[&r.parent_id]][2 * r.axis + r.upper as usize]
                .extend(r.domain[0].map(rational));
        }
    }
    // Interface rectangles are disjoint in their interiors. Every
    // endpoint is already present on both sides before this pass.
    for i in &source.interfaces {
        if i.orientation.swap
            || i.orientation.flip_second
            || i.first.axis == 2
            || i.second.axis == 2
        {
            return Err("nonparallel strip contact");
        }
        for fwd in [true, false] {
            let (a, b) = if fwd {
                (&i.first, &i.second)
            } else {
                (&i.second, &i.first)
            };
            let knots = cuts[names[&a.parent_id]][2 * a.axis + a.upper as usize].clone();
            let b = &mut cuts[names[&b.parent_id]][2 * b.axis + b.upper as usize];
            b.extend(
                knots
                    .iter()
                    .filter_map(|x| transport(i, fwd, 0, x).map(|p| p.1)),
            );
            if b.len() > budget.saturating_add(1) {
                return Err("prism incidence budget");
            }
        }
    }
    Ok(cuts)
}

struct Layer {
    /// Indices of both ends of a generator.
    ids: Vec<[usize; 2]>,
    walls: Vec<Wall>,
    layout: Layout,
    caps: [Surface; 2],
    center: [Point3; 2],
}

enum Layout {
    Grid(usize, Vec<[usize; 2]>),
    Ring,
    Fan,
}

#[derive(Default)]
struct Vertices<'a> {
    ids: Map<(&'a str, Point3), usize>,
    points: Vec<Point3>,
}
impl<'a> Vertices<'a> {
    fn generator<C: Coefficient>(
        &mut self,
        p: &'a TensorParent<C>,
        side: usize,
        t: Q,
    ) -> Result<[usize; 2]> {
        let mut x = [Q::zero(), Q::zero()];
        x[side / 2] = fraction((side % 2) as i64, 1);
        x[1 - side / 2] = t;
        self.at(p, x)
    }
    fn at<C: Coefficient>(&mut self, p: &'a TensorParent<C>, uv: [Q; 2]) -> Result<[usize; 2]> {
        let mut pair = [0; 2];
        for (k, v) in pair.iter_mut().enumerate() {
            let u = [uv[0].clone(), uv[1].clone(), fraction(k as i64, 1)];
            let mut args = [Ratio::zero(); 3];
            for j in 0..3 {
                args[j] = stored_ratio(u[j].clone()).map_err(|_| "local station range")?;
            }
            let key = (p.id.as_str(), u);
            *v = if let Some(&v) = self.ids.get(&key) {
                v
            } else {
                let id = self.points.len();
                self.points
                    .push(p.evaluate(args).map_err(|_| "prism point")?.point);
                self.ids.insert(key, id);
                id
            };
        }
        Ok(pair)
    }
}

fn section<C: Coefficient>(
    source: &TensorBody<C>,
    p: &TensorParent<C>,
    side: usize,
    range: [&Q; 2],
) -> Result<Option<usize>> {
    let mut found = None;
    for (i, s) in source.boundary_regions.iter().enumerate() {
        let r = &s.region;
        if r.parent_id == p.id
            && 2 * r.axis + r.upper as usize == side
            && rational(r.domain[0][0]) <= *range[0]
            && rational(r.domain[0][1]) >= *range[1]
            && found.replace(i).is_some()
        {
            return Err("duplicate prism exterior");
        }
    }
    Ok(found)
}

fn span_support<C: Coefficient>(
    span: &crate::nurbs_volume::BezierCellView<C>,
    side: usize,
    id: usize,
) -> Result<Surface> {
    let d = span.domain.map(|r| r.map(rational));
    let block = BezierBlock {
        id: span.block.id.clone(),
        degrees: span.block.degrees,
        controls: restricted_controls(span, &d).map_err(|_| "prism support")?,
    };
    let (n, c) = support::classify(&block, cycles(&[0, 1, 2, 3, 4, 5, 6, 7])[side])?;
    Ok((id, n, c))
}

fn check_prism<C: Coefficient>(p: &TensorParent<C>) -> Result<[Point3; 2]> {
    let center = |end| {
        p.evaluate([Ratio::new(1, 2)?, Ratio::new(1, 2)?, end])
            .map(|v| v.point)
            .map_err(|_| "prism core")
    };
    let center = [center(Ratio::zero())?, center(Ratio::one())?];
    let h = difference(&center[1], &center[0]);
    let axis = support::unit(h.clone())?;
    // A translated control net proves the same ruled prism on the
    // entire face. Checking just the generators' endpoints would not.
    for row in p.controls.chunks_exact(p.shape[2]) {
        let xyz =
            |control: &[C; 4]| support::xyz(&control.clone().map(|x| Q::from_integer(x.into())));
        let start = xyz(&row[0]);
        if !dot(&axis, &difference(&start, &center[0])).is_zero() {
            return Err("nonplanar prism cap");
        }
        // An existing analysis partition can have several height spans.
        // On a degree-one generator its control sites are the knots.
        // Only absorb them when the whole map remains the same line.
        for (c, &knot) in row.iter().zip(&p.knots[2][1..]) {
            if c[3] != row[0][3] || difference(&xyz(c), &start) != mul(&h, &rational(knot)) {
                return Err("nonprismatic section");
            }
        }
    }
    Ok(center)
}

fn strip<'a, C: Coefficient>(
    source: &TensorBody<C>,
    p: &'a TensorParent<C>,
    cuts: Cuts,
    balanced: bool,
    v: &mut Vertices<'a>,
) -> Result<Layer> {
    let spans = p.extract_bezier().map_err(|_| "prism span range")?;
    let cap = |side| -> Result<Surface> {
        let id = section(source, p, side, [&Q::zero(), &Q::one()])?.ok_or("missing prism cap")?;
        let end = fraction((side % 2) as i64, 1);
        let span = spans
            .iter()
            .find(|s| rational(s.domain[2][side % 2]) == end)
            .ok_or("missing prism cap span")?;
        span_support(span, side, id)
    };
    let caps = [cap(4)?, cap(5)?];
    let center = check_prism(p)?;
    let mut ids = vec![];
    let mut walls = vec![];
    // Outward side traversal seen from the positive cap.
    for j in [2, 1, 3, 0] {
        let t: Vec<_> = cuts[j].iter().collect();
        let k = j / 2;
        for pair in t.windows(2) {
            let (a, b) = if j == 2 || j == 1 {
                (pair[0], pair[1])
            } else {
                (pair[1], pair[0])
            };
            let mut index = |x: Q| -> Result<usize> {
                ids.push(v.generator(p, j, x)?);
                Ok(ids.len() - 1)
            };
            let i = index(a.clone())?;
            let m = if balanced {
                None
            } else {
                Some(index((a + b) * fraction(1, 2))?)
            };
            let end = index(b.clone())?;
            let surface = if let Some(id) = section(source, p, j, [pair[0], pair[1]])? {
                let s = spans
                    .iter()
                    .find(|s| {
                        rational(s.domain[k][j % 2]) == fraction((j % 2) as i64, 1)
                            && rational(s.domain[1 - k][0]) <= *pair[0]
                            && rational(s.domain[1 - k][1]) >= *pair[1]
                    })
                    .ok_or("prism wall crosses a knot")?;
                Some(span_support(s, j, id)?)
            } else {
                None
            };
            if let Some(m) = m {
                walls.push((i, m, surface.clone()));
                walls.push((m, end, surface));
            } else {
                walls.push((i, end, surface));
            }
        }
    }
    let layout = if !balanced {
        Layout::Fan
    } else if counts::rectangular(&cuts) {
        Layout::Grid(cuts[2].len(), counts::grid(p, &cuts, v)?)
    } else {
        Layout::Ring
    };
    Ok(Layer {
        layout,
        ids,
        walls,
        caps,
        center,
    })
}

#[derive(Default)]
struct Net {
    cells: Vec<Cell>,
    points: Vec<Point3>,
    regions: Map<Face, usize>,
    normals: Map<Face, Point3>,
    tubes: Map<usize, Tube>,
}

impl Net {
    fn pair(&mut self, p: [Point3; 2]) -> [usize; 2] {
        let n = self.points.len();
        self.points.extend(p);
        [n, n + 1]
    }
    fn surface(&mut self, face: Face, (i, n, t): &Surface) -> Result<()> {
        let key = key(face);
        if self.regions.insert(key, *i).is_some() {
            return Err("duplicate prism surface");
        }
        self.normals.insert(key, n.clone());
        if let Some(t) = t {
            let mut t = t.clone();
            if let Some(first) = self
                .tubes
                .values()
                .find(|other| dot(&other.axis, &t.axis).abs() == Q::one())
            {
                t.axis = first.axis.clone();
            }
            self.tubes.insert(*i, t);
        }
        Ok(())
    }
    fn push(&mut self, quad: [[usize; 2]; 4], caps: &[Surface; 2]) -> Result<()> {
        let cell = from_fn(|i| quad[i % 4][i / 4]);
        let sides = cycles(&cell);
        self.surface(sides[4], &caps[0])?;
        self.surface(sides[5], &caps[1])?;
        self.cells.push(cell);
        Ok(())
    }

    // A ring of even valence needs no cuts on adjacent faces. Place the
    // inside vertices on nearly equal radii. Unlike a direct centre fan,
    // a line with many collinear exterior stations then has no forced
    // flat corners. Only the later exact sign check can certify this move.
    fn ring(
        &mut self,
        outer: &[[usize; 2]],
        center: [Point3; 2],
        caps: &[Surface; 2],
    ) -> Result<()> {
        let n = outer.len();
        if n < 6 || n % 2 != 0 {
            return Err("invalid transition rim");
        }
        let radii = outer
            .iter()
            .map(|v| {
                let x = difference(&self.points[v[0]], &center[0]);
                dot(&x, &x)
            })
            .collect::<Vec<_>>();
        let min = radii.iter().min().unwrap();
        if min.is_zero() {
            return Err("collapsed transition spoke");
        }
        let mut inner = Vec::new();
        for (pair, r) in outer.iter().zip(&radii) {
            let t = crate::exact::polynomial::sqrt_enclosure(&(min / r), 16)?.0 * fraction(1, 2);
            inner.push(self.pair(from_fn(|k| {
                let d = difference(&self.points[pair[k]], &center[k]);
                add(&center[k], &mul(&d, &t))
            })));
        }
        let hub = self.pair(center);
        for i in 0..n {
            let j = (i + 1) % n;
            self.push([outer[i], outer[j], inner[i], inner[j]], caps)?;
            if i % 2 == 0 {
                self.push([inner[i], inner[j], inner[(i + n - 1) % n], hub], caps)?;
            }
        }
        Ok(())
    }

    fn fill(&mut self, layer: Layer, root: &[usize], budget: usize) -> Result<()> {
        let v = layer
            .ids
            .iter()
            .map(|ids| ids.map(|i| root[i]))
            .collect::<Vec<_>>();
        let mut rim = Map::new();
        for (i, j, s) in layer.walls {
            let [a, b] = v[i];
            let [x, y] = v[j];
            if let Some(t) = s {
                self.surface([a, x, y, b], &t)?;
            }
            if rim.insert(v[i], v[j]).is_some() {
                return Err("repeated prism vertex");
            }
        }
        if matches!(layer.layout, Layout::Ring) {
            // The directed intervals on a descending side are stored in
            // increasing knot order. Follow incidence, never list order.
            let mut outer = Vec::new();
            let mut x = v[0];
            while let Some(next) = rim.remove(&x) {
                outer.push(x);
                x = next;
            }
            if x != v[0] || !rim.is_empty() {
                return Err("disconnected transition rim");
            }
            return self.ring(&outer, layer.center, &layer.caps);
        }
        if let Layout::Grid(stride, g) = layer.layout {
            let at = |i: usize| g[i].map(|v| root[v]);
            for i in 0..g.len() - stride {
                if i % stride == stride - 1 {
                    continue;
                }
                self.push(
                    [at(i), at(i + 1), at(i + stride), at(i + stride + 1)],
                    &layer.caps,
                )?;
            }
            return Ok(());
        }
        let center = self.pair(layer.center.clone());
        let mut spokes = Map::new();
        for triple in v.chunks_exact(3) {
            let (a, m, b) = (triple[0], triple[1], triple[2]);
            if rim.len() == 8 {
                self.push(
                    [
                        a,
                        m,
                        *rim.iter()
                            .find(|(_, u)| **u == a)
                            .ok_or("open prism rim")?
                            .0,
                        center,
                    ],
                    &layer.caps,
                )?;
            } else {
                let [l, r] = [a, b].map(|x| {
                    *spokes.entry(x).or_insert_with(|| {
                        self.pair(from_fn(|k| {
                            mul(&add(&self.points[x[k]], &layer.center[k]), &fraction(1, 2))
                        }))
                    })
                });
                let g = self.pair(from_fn(|k| {
                    mul(
                        &add(&mul(&self.points[m[k]], &fraction(2, 1)), &layer.center[k]),
                        &fraction(1, 3),
                    )
                }));
                for quad in [[a, m, l, g], [m, b, g, r], [l, g, center, r]] {
                    self.push(quad, &layer.caps)?;
                }
            }
            if self.cells.len() > budget {
                return Err("local closure cell budget exceeded");
            }
        }
        Ok(())
    }

    fn close(self) -> Result<Stock> {
        let topology = Complex::build(&self.cells)?;
        if self.regions.len() != topology.owners.values().filter(|v| v.len() == 1).count()
            || self
                .regions
                .keys()
                .any(|f| topology.owners.get(f).is_none_or(|v| v.len() != 1))
        {
            return Err("unmatched prism boundary");
        }
        let view = SharpView {
            cells: self.cells,
            points: self.points,
            turns: Map::new(),
            regions: self.regions,
        };
        let mut stock = Stock {
            view,
            topology,
            normals: self.normals,
            tubes: self.tubes,
            bows: Map::new(),
        };
        for (&e, pair) in &stock.topology.boundary {
            let c = stock.topology.cycle[&pair[0]];
            let i = rim(c)
                .iter()
                .position(|k| k == &e)
                .ok_or("missing prism edge")?;
            let dir = difference(&stock.view.points[c[(i + 1) % 4]], &stock.view.points[c[i]]);
            // Generators have constant normals. On each minor circular
            // cap edge the side normal is radial and the cap normal
            // constant. The chord has positive tangent projection.
            let turn = |v| {
                let a = stock.outward(&pair[0], v);
                let b = stock.outward(&pair[1], v);
                if a == b {
                    return Ok(Turn::Smooth);
                }
                if !dot(&a, &b).is_zero() {
                    return Err("oblique prism corner");
                }
                let sign = dot(&dir, &cross(&a, &b));
                if sign.is_zero() {
                    return Err("flat prism corner");
                }
                Ok(if sign.is_positive() {
                    Turn::Convex
                } else {
                    Turn::Reentrant
                })
            };
            let t = turn(e[0])?;
            if turn(e[1])? != t {
                return Err("inconsistent prism orientation");
            }
            stock.view.turns.insert(e, t);
        }
        stock.angular()?;
        Ok(stock)
    }
}

pub(super) fn stock<C: Coefficient>(source: &TensorBody<C>, budget: usize) -> Result<Stock> {
    if source.parents.len() > budget {
        return Err("prism budget exceeded");
    }
    let cuts = events(source, budget)?;
    let grid = counts::balance(source, &cuts, budget);
    let balanced = grid.is_some();
    let mut v = Vertices::default();
    let layers = source
        .parents
        .iter()
        .zip(grid.unwrap_or(cuts))
        .map(|(p, cuts)| strip(source, p, cuts, balanced, &mut v))
        .collect::<Result<Vec<_>>>()?;
    let roots = identify(source, &v.ids, &v.points)?;
    let mut net = Net::default();
    let mut id = Map::new();
    let root = roots
        .into_iter()
        .map(|i| {
            *id.entry(i).or_insert_with(|| {
                net.points.push(v.points[i].clone());
                net.points.len() - 1
            })
        })
        .collect::<Vec<_>>();
    for l in layers {
        net.fill(l, &root, budget)?;
    }
    net.close()
}
