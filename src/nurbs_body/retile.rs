//! Opt-in analysis retiling. Replace a full parent interface by a moved
//! internal knot sheet. Parent-side parameters change; design labels do not.
use super::{map_class::MapClass, BoundaryRegion, NurbsBody, NurbsVolume, Ratio, VolumeInterface};
use crate::exact::{
    bezier::Q,
    spline_tensor::{control_count, coordinates, index},
};
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, &'static str>;

/// The two source domains become the low and high halves along `axis`.
/// The result keeps `low` as its analysis identifier. Only the cavity
/// exterior has the old pointwise correspondence, not the moved sheet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Splice {
    pub low: String,
    pub high: String,
    pub axis: usize,
    pub moved_rows: usize,
}

fn half(t: Ratio, high: bool) -> Result<Ratio> {
    let x = if high {
        t.checked_add(Ratio::one())?
    } else {
        t
    };
    x.checked_mul(Ratio::new(1, 2)?)
}

fn eligible(link: &VolumeInterface) -> Result<Splice> {
    let (a, b) = if link.first.upper {
        (&link.first, &link.second)
    } else {
        (&link.second, &link.first)
    };
    let o = &link.orientation;
    let whole = [[Ratio::zero(), Ratio::one()]; 2];
    if !a.upper
        || b.upper
        || a.axis != b.axis
        || a.parent_id == b.parent_id
        || o.swap
        || o.flip_first
        || o.flip_second
        || a.domain != whole
        || b.domain != whole
    {
        return Err("expected one aligned full interface");
    }
    Ok(Splice {
        low: a.parent_id.clone(),
        high: b.parent_id.clone(),
        axis: a.axis,
        moved_rows: 0,
    })
}

// A full-multiplicity break separates the edited terminal span from all
// other spans. Control-to-span incidence then uses simple degree strides.
fn segmented(p: &NurbsVolume) -> bool {
    (0..3).all(|a| {
        let d = p.degrees[a];
        let k = &p.knots[a];
        k.first() == Some(&Ratio::zero())
            && k.last() == Some(&Ratio::one())
            && k[d + 1..k.len() - d - 1]
                .chunk_by(|a, b| a == b)
                .all(|r| r.len() == d)
    })
}

fn matching(a: &NurbsVolume, b: &NurbsVolume, k: usize) -> bool {
    a.degrees == b.degrees
        && a.degrees[k] == 3
        && segmented(a)
        && segmented(b)
        && (0..3).all(|i| i == k || (a.knots[i] == b.knots[i] && a.shape[i] > 2))
}

fn gauge(h: [i64; 4], w: i64) -> [Q; 4] {
    h.map(|c| Q::new(c.into(), w.into()))
}

fn concatenate(a: &NurbsVolume, b: &NurbsVolume, k: usize) -> Result<NurbsVolume> {
    let mut shape = a.shape;
    let mid = shape[k] - 1;
    shape[k] += b.shape[k] - 1;
    control_count(shape).map_err(|_| "combined net too large")?;
    let mut seam = [0; 3];
    seam[k] = mid;
    let wa = a.controls[index(a.shape, seam)][3];
    let wb = b.controls[0][3];
    let mut net = Vec::new();
    for mut pos in coordinates(shape) {
        if pos[k] <= mid {
            let h = gauge(a.controls[index(a.shape, pos)], wa);
            if pos[k] == mid {
                pos[k] = 0;
                if h != gauge(b.controls[index(b.shape, pos)], wb) {
                    return Err("inconsistent interface gauge");
                }
            }
            net.push(h);
        } else {
            pos[k] -= mid;
            net.push(gauge(b.controls[index(b.shape, pos)], wb));
        }
    }
    let mut knots = a.knots.clone();
    knots[k] = a.knots[k][..a.knots[k].len() - 1]
        .iter()
        .map(|t| half(*t, false))
        .chain(
            b.knots[k][b.degrees[k] + 1..]
                .iter()
                .map(|t| half(*t, true)),
        )
        .collect::<Result<_>>()?;
    NurbsVolume::from_exact(a.id.clone(), a.degrees, knots, shape, &net)
        .map_err(|_| "unrepresentable joined parent")
}

// Mark ALL coefficients active on a nonregular closed span. Neither its
// geometry nor its one-sided jets may change, even at a shared control.
fn protected(p: &NurbsVolume) -> Result<Vec<bool>> {
    let mut lock = vec![false; p.controls.len()];
    let counts = std::array::from_fn(|i| (p.shape[i] - 1) / p.degrees[i]);
    let spans = p.extract_bezier().map_err(|_| "cannot classify spans")?;
    if spans.len() != counts.iter().product::<usize>() {
        return Err("invalid segment layout");
    }
    for (pos, span) in coordinates(counts).zip(spans) {
        if span.map_class()? != MapClass::Regular {
            for local in coordinates(p.degrees.map(|x| x + 1)) {
                let c = std::array::from_fn(|i| pos[i] * p.degrees[i] + local[i]);
                lock[index(p.shape, c)] = true;
            }
        }
    }
    Ok(lock)
}

fn squared(x: &[Q; 4], y: &[Q; 4]) -> Q {
    (0..3).map(|d| (&x[d] - &y[d]).pow(2)).sum()
}

fn redistribute(
    p: &NurbsVolume,
    mid: usize,
    link: &mut Splice,
    factor: u32,
) -> Result<NurbsVolume> {
    let k = link.axis;
    let lock = protected(p)?;
    let mut net = p.controls.iter().map(|v| gauge(*v, 1)).collect::<Vec<_>>();
    let mut shape = p.shape;
    shape[k] = 1;
    let factor = Q::from_integer(factor.into()).pow(2);
    for mut pos in coordinates(shape) {
        if (0..3).any(|a| a != k && (pos[a] == 0 || pos[a] + 1 == p.shape[a])) {
            continue;
        }
        let row: [usize; 7] = std::array::from_fn(|i| {
            pos[k] = mid - 3 + i;
            index(p.shape, pos)
        });
        if row[1..6].iter().any(|i| lock[*i]) || row.iter().any(|i| net[*i][3] != net[row[0]][3]) {
            continue;
        }
        let dist = |i: usize, j: usize| squared(&net[row[i]], &net[row[j]]);
        if dist(2, 3) * &factor >= dist(0, 3) && dist(3, 4) * &factor >= dist(3, 6) {
            continue;
        }
        let left = net[row[0]].clone();
        let right = net[row[6]].clone();
        let linear = |i: usize| {
            std::array::from_fn(|d| &left[d] + (&right[d] - &left[d]) * Q::new(i.into(), 6.into()))
        };
        if linear(3) == net[row[3]] {
            continue;
        }
        for (i, &j) in row.iter().enumerate().take(6).skip(1) {
            net[j] = linear(i);
        }
        link.moved_rows += 1;
    }
    if link.moved_rows == 0 {
        return Err("no movable compressed row");
    }
    let result = p
        .replace_controls_exact(&net)
        .map_err(|_| "unrepresentable retiling")?;
    if protected(&result)? != lock {
        return Err("regularity changed");
    }
    Ok(result)
}

impl Splice {
    fn touches(&self, id: &str) -> bool {
        id == self.low || id == self.high
    }
    fn remap(&self, r: &mut BoundaryRegion) -> Result<()> {
        if !self.touches(&r.parent_id) {
            return Ok(());
        }
        let high = r.parent_id == self.high;
        if r.axis != self.axis {
            let tangent = self.axis - usize::from(r.axis < self.axis);
            for t in &mut r.domain[tangent] {
                *t = half(*t, high)?;
            }
        } else if high != r.upper {
            return Err("unexpected remaining seam region");
        }
        r.parent_id.clone_from(&self.low);
        Ok(())
    }
    fn apply(&self, body: &mut NurbsBody, merged: NurbsVolume) -> Result<()> {
        body.parents.retain(|p| p.id != self.high);
        *body
            .parents
            .iter_mut()
            .find(|p| p.id == self.low)
            .ok_or("missing retained parent")? = merged;
        body.interfaces.retain(|r| {
            eligible(r).map_or(true, |s| {
                s.low != self.low || s.high != self.high || s.axis != self.axis
            })
        });
        for link in &mut body.interfaces {
            self.remap(&mut link.first)?;
            self.remap(&mut link.second)?;
            if link.first.parent_id == link.second.parent_id && self.touches(&link.first.parent_id)
            {
                return Err("cavity contains a second contact");
            }
        }
        for face in &mut body.boundary_regions {
            self.remap(&mut face.region)?;
        }
        Ok(())
    }
}

impl NurbsBody {
    /// Analysis copy of an already audited, embedded material complex.
    /// Scan full, co-oriented cubic contacts in incidence order. The first
    /// certified candidate reserves both parents. No cross-gap welding.
    /// `factor` is the minimum chord / end handle ratio (strict).
    pub fn retile_compressed(&self, factor: u32, budget: usize) -> Result<(Self, Vec<Splice>)> {
        if factor <= 3 {
            return Err("compression factor must exceed cubic degree");
        }
        self.validate_structure()?;
        self.certified_spans(budget)?;
        let mut result = self.clone();
        let mut edits = Vec::new();
        let mut used = BTreeSet::new();
        for face in &self.interfaces {
            let Ok(mut s) = eligible(face) else { continue };
            if used.contains(&s.low)
                || used.contains(&s.high)
                || self
                    .embedded_edges
                    .iter()
                    .flat_map(|e| &e.segments)
                    .any(|f| s.touches(&f.parent_id))
            {
                continue;
            }
            let a = self.parent(&s.low)?;
            let b = self.parent(&s.high)?;
            if !matching(a, b, s.axis) {
                continue;
            }
            let mid = a.shape[s.axis] - 1;
            let Ok(net) = concatenate(a, b, s.axis) else {
                continue;
            };
            let Ok(out) = redistribute(&net, mid, &mut s, factor) else {
                continue;
            };
            s.apply(&mut result, out)?;
            used.extend([s.low.clone(), s.high.clone()]);
            edits.push(s);
        }
        if edits.is_empty() {
            return Err("no certified interface replacement");
        }
        result.validate_structure()?;
        result.certified_spans(budget)?;
        Ok((result, edits))
    }
}
