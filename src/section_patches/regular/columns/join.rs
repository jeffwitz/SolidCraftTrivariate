//! Exact affine pullbacks to each parent. A common knot partition
//! is used only by the native trace validator.
use super::*;
use crate::{
    incidence::Orientation,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::rational,
};

type Domains = BTreeMap<(String, usize), [Q; 2]>;

// Record intended incidence before planning. Two equally truncated traces
// must not certify each other. A clipped separator uses its actual subspan.
pub(super) fn domains(columns: &[Column], shared: &BTreeSet<String>) -> Result<Domains> {
    let mut domains = Domains::new();
    for column in columns {
        for s in &column.sketch.outer.spans {
            if !shared.contains(&s.entity_id) {
                continue;
            }
            let source = s.source.as_ref().ok_or("column without source")?;
            let mut range = source.interval.clone();
            range.sort();
            domains
                .entry((s.entity_id.clone(), source.span_index))
                .and_modify(|r| {
                    r[0] = r[0].clone().min(range[0].clone());
                    r[1] = r[1].clone().max(range[1].clone());
                })
                .or_insert(range);
        }
    }
    if domains.keys().map(|k| k.0.clone()).collect::<BTreeSet<_>>() != *shared {
        return Err("unidentified shared source".into());
    }
    Ok(domains)
}

pub(super) type Walls = BTreeMap<(String, usize), BTreeMap<usize, Vec<Wall>>>;
pub(super) struct Wall {
    design: DesignBoundaryRegion,
    z: [Q; 2],
    t: [Q; 2],
}

pub(super) fn add(
    walls: &mut Walls,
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
    walls
        .entry(key)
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

    fn expose(&self, body: &mut NurbsBody, [a, b]: &[Q; 2]) -> Result<()> {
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

fn pair(body: &mut NurbsBody, left: &[Wall], right: &[Wall], expected: [Q; 2]) -> Result<()> {
    let z = overlap(left[0].z.clone(), right[0].z.clone()).ok_or("disconnected column heights")?;

    for side in [left, right] {
        let mut ranges: Vec<_> = side.iter().map(Wall::range).collect();
        ranges.sort();
        let span = [
            ranges.first().unwrap()[0].clone(),
            ranges.last().unwrap()[1].clone(),
        ];
        if span != expected || ranges.windows(2).any(|p| p[0][1] != p[1][0]) {
            return Err("uncovered or repeated column source".into());
        }
        for w in side {
            w.expose(body, &z)?;
        }
    }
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

pub(super) fn connect(body: &mut NurbsBody, walls: Walls, mut expected: Domains) -> Result<usize> {
    if walls.len() != expected.len() {
        return Err("missing column incidence".into());
    }
    let start = body.interfaces.len();
    for (key, sides) in walls {
        let mut it = sides.values();
        let (Some(a), Some(b), None) = (it.next(), it.next(), it.next()) else {
            return Err("column source needs two owners".into());
        };
        pair(
            body,
            a,
            b,
            expected.remove(&key).ok_or("unexpected column incidence")?,
        )?;
    }
    Ok(body.interfaces.len() - start)
}
