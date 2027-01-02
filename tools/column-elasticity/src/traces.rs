//! Exact affine propagation on native parameter lines. Each elementary
//! interval owns a single oriented array of physical nodes and weights.
use super::*;
use solidcraft_trivariate::nurbs_interface::BoundaryRegion;
use std::collections::VecDeque;
type Line = (usize, usize, Q);
type Piece = (Line, Interval);
type Links = BTreeMap<Line, Vec<(Interval, Line, Interval)>>;
type Marks = BTreeMap<Line, BTreeSet<Q>>;
type Relation = (Line, Interval, Line, Interval);
type ContactSpans = BTreeMap<Relation, (Interval, Vec<Interval>)>;
pub struct Segment {
    pub domain: Interval,
    pub range: [f64; 2],
    pub ids: Vec<usize>,
    pub weights: Vec<f64>,
    pub root: usize,
    pub reverse: bool,
}
#[derive(Default)]
pub struct Traces {
    pub edges: Vec<Vec<Segment>>,
    pub nodes: BTreeMap<[Q; 2], usize>,
    pub shared: usize,
    pub gauges: usize,
}
fn line(c: &Cell, s: usize) -> Line {
    (c.parent, s / 2, c.uv[s / 2][s % 2].clone())
}
fn relation(l: Line, a: Interval, r: Line, b: Interval) -> Relation {
    let mut sorted_b = b.clone();
    let reversed = sorted_b[0] > sorted_b[1];
    if reversed {
        sorted_b.reverse();
    }
    if (l.clone(), a.clone()) <= (r.clone(), sorted_b.clone()) {
        (l, a, r, b)
    } else {
        let mut target = a;
        if reversed {
            target.reverse();
        }
        (r, sorted_b, l, target)
    }
}
fn add_relation(key: Relation, marks: &mut Marks, links: &mut Links) -> Result<()> {
    let (l, a, r, b) = key;
    for (from_line, from, to_line, to) in [(&l, &a, &r, &b), (&r, &b, &l, &a)] {
        let mut from = from.clone();
        let mut to = to.clone();
        if from[0] > from[1] {
            from.reverse();
            to.reverse();
        }
        marks
            .get_mut(from_line)
            .ok_or("missing interface trace")?
            .extend(from.clone());
        links
            .entry(from_line.clone())
            .or_default()
            .push((from, to_line.clone(), to));
    }
    Ok(())
}
fn face(
    body: &WideNurbsBody,
    heights: &BTreeMap<usize, &Interval>,
    region: &BoundaryRegion,
) -> Result<(Line, Interval, Interval, Interval)> {
    if region.axis > 1 {
        return Err("horizontal contact".into());
    }
    let parent = body
        .parents
        .iter()
        .position(|v| v.id == region.parent_id)
        .ok_or("missing column")?;
    let z = heights[&parent];
    Ok((
        (parent, region.axis, int(region.upper as i128)),
        region.domain[0].map(q),
        region.domain[1].map(|t| mix(z, &q(t))),
        z.clone(),
    ))
}
fn collect_contacts(
    body: &WideNurbsBody,
    heights: &BTreeMap<usize, &Interval>,
) -> Result<ContactSpans> {
    let mut contacts = ContactSpans::new();
    for link in &body.interfaces {
        let (l, a, z, x) = face(body, heights, &link.first)?;
        let (r, mut b, w, y) = face(body, heights, &link.second)?;
        let common = [
            x[0].clone().max(y[0].clone()),
            x[1].clone().min(y[1].clone()),
        ];
        if link.orientation.swap
            || link.orientation.flip_second
            || z != w
            || common[0] >= common[1]
            || z[0] < common[0]
            || z[1] > common[1]
        {
            return Err("invalid vertical interface span".into());
        }
        if link.orientation.flip_first {
            b.reverse()
        }
        let contact = contacts
            .entry(relation(l, a, r, b))
            .or_insert_with(|| (common.clone(), Vec::new()));
        if contact.0 != common {
            return Err("inconsistent shared height interval".into());
        }
        contact.1.push(z);
    }
    Ok(contacts)
}
fn connect_covered_contacts(
    contacts: ContactSpans,
    marks: &mut Marks,
    links: &mut Links,
) -> Result<()> {
    for (key, (common, mut spans)) in contacts {
        spans.sort();
        let mut next = common[0].clone();
        for span in spans {
            if span[0] != next || span[1] <= span[0] {
                return Err("incomplete or overlapping vertical trace coverage".into());
            }
            next = span[1].clone();
        }
        if next != common[1] {
            return Err("incomplete vertical trace coverage".into());
        }
        add_relation(key, marks, links)?;
    }
    Ok(())
}
fn graph(body: &WideNurbsBody, cells: &[Cell]) -> Result<(Links, Marks)> {
    let mut marks = Marks::new();
    let mut links = Links::new();
    let mut heights = BTreeMap::new();
    for c in cells {
        heights.insert(c.parent, &c.z);
        for s in 0..4 {
            marks
                .entry(line(c, s))
                .or_default()
                .extend(c.uv[1 - s / 2].clone())
        }
    }
    // Wall selections may terminate inside a native span. Carry their
    // endpoints through the same oriented closure as volume interfaces.
    for wall in &body.boundary_regions {
        if wall.region.axis < 2 {
            let (line, range, _, _) = face(body, &heights, &wall.region)?;
            marks.get_mut(&line).ok_or("lost wall trace")?.extend(range);
        }
    }
    let contacts = collect_contacts(body, &heights)?;
    connect_covered_contacts(contacts, &mut marks, &mut links)?;
    let mut todo: VecDeque<_> = marks.keys().cloned().collect();
    let mut budget = 100000;
    while let Some(k) = todo.pop_front() {
        for (a, m, b) in links.get(&k).into_iter().flatten() {
            let mapped: Vec<_> = marks[&k]
                .range(&a[0]..=&a[1])
                .map(|t| mix(b, &local(a, t)))
                .collect();
            let dest = marks.get_mut(m).unwrap();
            let before = dest.len();
            dest.extend(mapped);
            if dest.len() != before {
                if budget == 0 {
                    return Err("trace closure budget".into());
                }
                budget -= 1;
                todo.push_back(m.clone())
            }
        }
    }
    Ok((links, marks))
}
fn orient(
    piece: Piece,
    root: usize,
    seen: &mut BTreeMap<Piece, (usize, bool)>,
    links: &Links,
) -> Result<()> {
    let mut todo = vec![(piece, false)];
    while let Some((key, flip)) = todo.pop() {
        if let Some(old) = seen.get(&key) {
            if *old != (root, flip) {
                return Err("inconsistent wall orientation".into());
            }
            continue;
        }
        let (k, iv) = &key;
        for (a, m, b) in links.get(k).into_iter().flatten() {
            if a[0] <= iv[0] && iv[1] <= a[1] {
                let mut range = iv.each_ref().map(|t| mix(b, &local(a, t)));
                let reversed = range[0] > range[1];
                if reversed {
                    range.reverse()
                }
                todo.push(((m.clone(), range), flip ^ reversed))
            }
        }
        seen.insert(key, (root, flip));
    }
    Ok(())
}
// Interpolate the homogeneous polynomial at a trace station exactly.
pub(crate) fn sample(c: &Cell, s: usize, p: usize, x: &Q) -> H {
    let t = x * int(p as i128);
    let mut h = std::array::from_fn(|_| int(0));
    for i in 0..=p {
        let a = (0..=p).filter(|&j| j != i).fold(int(1), |a, j| {
            a * (&t - int(j as i128)) / int(i as i128 - j as i128)
        });
        let node = &c.net[index(p, s / 2, s % 2, i)];
        for k in 0..3 {
            h[k] += &a * &node[k]
        }
    }
    h
}
impl Traces {
    fn id(&mut self, h: &H) -> usize {
        let n = self.nodes.len();
        *self.nodes.entry(point(h)).or_insert(n)
    }
    pub fn build(body: &WideNurbsBody, cells: &[Cell], p: usize) -> Result<Self> {
        let (links, marks) = graph(body, cells)?;
        let mut seen = BTreeMap::new();
        let mut roots: Vec<(Vec<usize>, Vec<Q>, usize)> = Vec::new();
        let mut out = Self::default();
        for c in cells {
            for i in 1..p {
                for j in 1..p {
                    out.id(&c.net[i * (p + 1) + j]);
                }
            }
            for s in 0..4 {
                let l = line(c, s);
                let a = &c.uv[1 - s / 2];
                let cuts = marks[&l].range(&a[0]..=&a[1]).cloned().collect::<Vec<_>>();
                let mut edge = Vec::new();
                for pair in cuts.windows(2) {
                    let iv = [pair[0].clone(), pair[1].clone()];
                    let key = (l.clone(), iv.clone());
                    let t = iv.each_ref().map(|x| local(a, x));
                    let range = t.each_ref().map(real);
                    if range[1] <= range[0] {
                        return Err("indistinguishable trace breaks".into());
                    }
                    let mut ids = Vec::new();
                    let mut w = Vec::new();
                    for u in stations(&t, p) {
                        let h = sample(c, s, p, &u);
                        if h[2] <= int(0) {
                            return Err("trace denominator".into());
                        }
                        ids.push(out.id(&h));
                        w.push(h[2].clone());
                    }
                    if !seen.contains_key(&key) {
                        orient(key.clone(), roots.len(), &mut seen, &links)?;
                        roots.push((ids.clone(), w.clone(), 0));
                    }
                    let (root, reverse) = seen[&key];
                    let (nodes, weights, visits) = &mut roots[root];
                    let mut common = weights.clone();
                    if reverse {
                        common.reverse()
                    }
                    let mut check = ids.clone();
                    if reverse {
                        check.reverse()
                    }
                    if &check != nodes {
                        return Err("trace node mismatch".into());
                    }
                    if w.iter()
                        .zip(&common)
                        .any(|(x, y)| x * &common[0] != y * &w[0])
                    {
                        out.gauges += 1
                    }
                    *visits += 1;
                    if *visits == 2 {
                        out.shared += 1
                    }
                    edge.push(Segment {
                        domain: t,
                        range,
                        ids,
                        weights: common.iter().map(real).collect(),
                        root,
                        reverse,
                    });
                }
                out.edges.push(edge)
            }
        }
        Ok(out)
    }
}
