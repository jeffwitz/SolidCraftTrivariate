//! Exact affine pullbacks to each parent. A common knot partition
//! is used only by the native trace validator.
use super::*;
use crate::{
    incidence::Orientation,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::rational,
};

pub(super) type Key = (String, usize, [Q; 2]);
pub(super) type Domains = BTreeMap<Key, BTreeSet<usize>>;

// A cutter can leave several disconnected pieces of a single source span.
// Preserve all gaps, and reject even identical double coverage on both sides.
fn coverage(mut ranges: Vec<[Q; 2]>) -> Result<Vec<[Q; 2]>> {
    ranges.sort();
    let mut out: Vec<[Q; 2]> = vec![];
    for [a, b] in ranges {
        if a >= b {
            return Err("empty column source".into());
        }
        if let Some(last) = out.last_mut() {
            if a < last[1] {
                return Err("repeated column source".into());
            }
            if a == last[1] {
                last[1] = b;
                continue;
            }
        }
        out.push([a, b]);
    }
    Ok(out)
}

// Record intended incidence before planning. Two equally truncated traces
// must not certify each other. A clipped separator uses its actual subspan.
pub(super) fn domains(
    columns: &[Column],
    shared: &BTreeSet<String>,
    tracked: &BTreeSet<String>,
    ordered: bool,
) -> Result<Domains> {
    let mut domains = Domains::new();
    for (i, column) in columns.iter().enumerate() {
        let sketch = &column.sketch;
        for outline in
            std::iter::once(&sketch.outer).chain(sketch.operations.iter().map(|o| &o.contour))
        {
            for s in &outline.spans {
                if !shared.contains(&s.entity_id) && !tracked.contains(&s.entity_id) {
                    continue;
                }
                let src = s.source.as_ref().ok_or("column without source")?;
                let mut t = src.interval.clone();
                t.sort();
                let key = (s.entity_id.clone(), src.span_index, t);
                let owners = domains.entry(key).or_default();
                if !owners.insert(i) || (!ordered && owners.len() > 2) {
                    return Err("invalid source multiplicity".into());
                }
            }
        }
    }
    let mut paired = BTreeSet::new();
    let mut previous: Option<&Key> = None;
    for (k, v) in &domains {
        if previous.is_some_and(|p| p.0 == k.0 && p.1 == k.1 && p.2[1] > k.2[0]) {
            return Err("overlapping source atoms".into());
        }
        if v.len() >= 2 {
            paired.insert(k.0.clone());
        }
        previous = Some(k);
    }
    if paired != *shared {
        return Err("unidentified shared source".into());
    }
    // A history can remove a full-width strip. Closed boundary shells
    // alone do not prove that the remaining solid is connected. Each
    // link below must also pass the positive-height overlap check in pair.
    let mut reached = BTreeSet::from([0]);
    loop {
        let start = reached.len();
        for owners in domains.values() {
            for &i in owners {
                if reached.contains(&i) {
                    for &j in owners {
                        if !ordered || overlap(columns[i].z.clone(), columns[j].z.clone()).is_some()
                        {
                            reached.insert(j);
                        }
                    }
                }
            }
        }
        if reached.len() == columns.len() {
            break;
        }
        if start == reached.len() {
            return Err("disconnected column material".into());
        }
    }
    Ok(domains)
}

pub(super) type Walls = BTreeMap<Key, BTreeMap<usize, Vec<Wall>>>;
pub(super) struct Wall {
    pub(super) design: DesignBoundaryRegion,
    pub(super) z: [Q; 2],
    t: [Q; 2],
}

pub(super) fn add(
    walls: &mut Walls,
    domains: &Domains,
    design: DesignBoundaryRegion,
    i: usize,
    z: &[Q; 2],
) -> Result<()> {
    let source = design.metadata.field("source_domain")?;
    let key = (
        source.field("entity_id")?.text()?.to_string(),
        source.field("source_span_index")?.number()?,
    );
    let read = |j: &Json| -> Result<Q> {
        let den = j.field("denominator")?.number::<i128>()?;
        if den <= 0 {
            return Err("invalid source denominator".into());
        }
        Ok(Q::new(
            j.field("numerator")?.number::<i128>()?.into(),
            den.into(),
        ))
    };
    let [a, b] = source.field("oriented_subinterval")?.items()? else {
        return Err("missing interval".into());
    };
    let t = [read(a)?, read(b)?];
    if t[0] == t[1] {
        return Err("empty source interval".into());
    }
    let atom = domains
        .keys()
        .find(|k| k.0 == key.0 && k.1 == key.1 && t.iter().all(|u| k.2[0] <= *u && *u <= k.2[1]))
        .ok_or("trace crosses source atom")?;
    walls
        .entry(atom.clone())
        .or_default()
        .entry(i)
        .or_default()
        .push(Wall {
            design,
            t,
            z: z.clone(),
        });
    Ok(())
}

impl Wall {
    fn range(&self) -> [Q; 2] {
        let mut r = self.t.clone();
        r.sort();
        r
    }
    fn region(&self, t: [Q; 2], z: [Q; 2]) -> Result<BoundaryRegion> {
        let mut reg = self.design.region.clone();
        let [a, b] = reg.domain[0].map(rational);
        let mut u = t.map(|s| &a + (&b - &a) * (s - &self.t[0]) / (&self.t[1] - &self.t[0]));
        u.sort();
        let v = z.map(|h| (h - &self.z[0]) / (&self.z[1] - &self.z[0]));
        reg.domain = [
            [native::ratio(&u[0])?, native::ratio(&u[1])?],
            [native::ratio(&v[0])?, native::ratio(&v[1])?],
        ];
        Ok(reg)
    }

    fn expose<C>(&self, body: &mut TensorBody<C>, [a, b]: &[Q; 2]) -> Result<()> {
        for z in [
            [self.z[0].clone(), a.clone()],
            [b.clone(), self.z[1].clone()],
        ] {
            if z[0] < z[1] {
                let mut wall = self.design.clone();
                wall.region = self.region(self.range(), z)?;
                body.boundary_regions.push(wall);
            }
        }
        Ok(())
    }
}

fn overlap([a, b]: [Q; 2], [c, d]: [Q; 2]) -> Option<[Q; 2]> {
    let (lo, hi) = (a.max(c), b.min(d));
    (lo < hi).then_some([lo, hi])
}

fn pair<C>(
    body: &mut TensorBody<C>,
    left: &[Wall],
    right: &[Wall],
    expected: Vec<[Q; 2]>,
) -> Result<()> {
    let z = overlap(left[0].z.clone(), right[0].z.clone()).ok_or("disconnected column heights")?;

    for side in [left, right] {
        if coverage(side.iter().map(Wall::range).collect())? != expected {
            return Err("uncovered or repeated column source".into());
        }
        for w in side {
            w.expose(body, &z)?;
        }
    }
    stitch(body, left, right, &z)
}

fn stitch<C>(body: &mut TensorBody<C>, left: &[Wall], right: &[Wall], z: &[Q; 2]) -> Result<()> {
    for a in left {
        for b in right {
            if let Some(t) = overlap(a.range(), b.range()) {
                body.interfaces.push(VolumeInterface {
                    first: a.region(t.clone(), z.clone())?,
                    second: b.region(t, z.clone())?,
                    orientation: Orientation {
                        swap: false,
                        flip_first: (a.t[0] < a.t[1]) != (b.t[0] < b.t[1]),
                        flip_second: false,
                    },
                });
            }
        }
    }
    Ok(())
}

// A planar atom may support more than two columns but at most two
// owners at any open height. Check the entire source clock on each one.
fn stack<C>(
    body: &mut TensorBody<C>,
    sides: &BTreeMap<usize, Vec<Wall>>,
    expected: [Q; 2],
) -> Result<()> {
    let mut breaks = BTreeSet::new();
    for walls in sides.values() {
        if coverage(walls.iter().map(Wall::range).collect())? != vec![expected.clone()] {
            return Err("uncovered stack source".into());
        }
        breaks.extend(walls[0].z.clone());
    }
    for w in breaks.into_iter().collect::<Vec<_>>().windows(2) {
        let z = [w[0].clone(), w[1].clone()];
        let owners = sides
            .values()
            .filter(|v| v[0].z[0] <= z[0] && z[1] <= v[0].z[1])
            .collect::<Vec<_>>();
        match owners.as_slice() {
            [] => {}
            [side] => {
                for wall in *side {
                    let mut part = wall.design.clone();
                    part.region = wall.region(wall.range(), z.clone())?;
                    body.boundary_regions.push(part);
                }
            }
            [a, b] => stitch(body, a, b, &z)?,
            _ => return Err("nonmanifold vertical atom".into()),
        }
    }
    Ok(())
}

pub(super) fn connect<C>(
    body: &mut TensorBody<C>,
    walls: Walls,
    mut expected: Domains,
    ordered: bool,
) -> Result<usize> {
    if walls.len() != expected.len() {
        return Err("missing column incidence".into());
    }
    let start = body.interfaces.len();
    for (key, sides) in walls {
        if expected.remove(&key) != Some(sides.keys().copied().collect()) {
            return Err("unexpected column incidence".into());
        }
        if ordered {
            stack(body, &sides, key.2)?;
            continue;
        }
        let mut it = sides.into_values();
        let a = it.next().ok_or("missing source")?;
        if let Some(b) = it.next() {
            pair(body, &a, &b, vec![key.2])?;
        } else {
            if coverage(a.iter().map(Wall::range).collect())? != vec![key.2] {
                return Err("uncovered exposed source".into());
            }
            body.boundary_regions
                .extend(a.into_iter().map(|w| w.design));
        }
    }
    Ok(body.interfaces.len() - start)
}
