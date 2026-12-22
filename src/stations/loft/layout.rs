//! One separation tree for all levels. A proposed separator must lie in an
//! open gap between swept support intervals, not just between the centres.
use super::*;
use crate::curved_skeleton::{self, Loop};

#[derive(Clone, Debug, PartialEq)]
pub(super) struct Profile {
    pub bounds: [Point; 2],
    pub round: bool,
    pub ids: [String; 4],
}
impl Profile {
    pub fn centre(&self) -> Point {
        from_fn(|i| (&self.bounds[0][i] + &self.bounds[1][i]) / n(2))
    }
    pub fn corner(&self, k: usize) -> Point {
        let lo = &self.bounds[0];
        let hi = &self.bounds[1];
        let x = if matches!(k % 4, 1 | 2) { hi } else { lo };
        let y = if k % 4 >= 2 { hi } else { lo };
        [x[0].clone(), y[1].clone()]
    }
    pub(super) fn parse(l: &Loop) -> Result<Self> {
        let first = l.spans.first().ok_or("empty loft contour")?;
        if let Some((c, r)) = crate::section_patches::exact_circle(&first.controls) {
            for s in &l.spans {
                if s.entity_id != first.entity_id
                    || crate::section_patches::exact_circle(&s.controls).as_ref()
                        != Some(&(c.clone(), r.clone()))
                {
                    return Err("loft requires a single full circle entity".into());
                }
            }
            return Ok(Self {
                bounds: [c.clone().map(|x| x - &r), c.map(|x| x + &r)],
                round: true,
                ids: from_fn(|_| first.entity_id.clone()),
            });
        }
        if l.spans.len() != 4 || l.spans.iter().any(|s| !s.exact_line) {
            return Err("unsupported loft contour".into());
        }
        let p: Vec<Point> = l
            .spans
            .iter()
            .map(|s| {
                let h = &s.controls[0];
                from_fn(|i| &h[i] / &h[2])
            })
            .collect();
        let lo = from_fn(|i| p.iter().map(|a| a[i].clone()).min().unwrap());
        let hi = from_fn(|i| p.iter().map(|a| a[i].clone()).max().unwrap());
        let mut shape = Self {
            bounds: [lo, hi],
            round: false,
            ids: Default::default(),
        };
        for k in 0..4 {
            let (a, b) = (shape.corner(k), shape.corner(k + 1));
            let j = (0..4)
                .find(|&j| {
                    let (u, v) = (&p[j], &p[(j + 1) % 4]);
                    (u == &a && v == &b) || (u == &b && v == &a)
                })
                .ok_or("loft requires axis-aligned rectangle")?;
            shape.ids[k] = l.spans[j].entity_id.clone();
        }
        Ok(shape)
    }
}

pub(super) fn profiles(j: &Json) -> Result<Vec<Profile>> {
    let s = curved_skeleton::separated_section(j)?;
    if s.operations
        .iter()
        .any(|op| op.add || !op.z[0].is_zero() || op.z[1] != s.height)
    {
        return Err("loft requires through openings".into());
    }
    std::iter::once(&s.outer)
        .chain(s.operations.iter().map(|op| &op.contour))
        .map(Profile::parse)
        .collect()
}

pub(super) fn slots(levels: &[Vec<Profile>]) -> Result<Vec<Profile>> {
    let stock = &levels[0][0];
    if stock.round
        || levels
            .iter()
            .any(|l| l[0].round || l[0].bounds != stock.bounds)
    {
        return Err("multiple openings require stationary rectangular stock".into());
    }
    let mut slots = vec![stock.clone(); levels[0].len()];
    let mut stack = vec![(stock.clone(), (1..slots.len()).collect::<Vec<_>>())];
    while let Some((region, ids)) = stack.pop() {
        if let [i] = ids.as_slice() {
            slots[*i] = region;
            continue;
        }
        let mut best = None;
        for d in 0..2 {
            let mut spans: Vec<_> = ids
                .iter()
                .map(|&i| {
                    let lo = levels
                        .iter()
                        .map(|l| l[i].bounds[0][d].clone())
                        .min()
                        .unwrap();
                    let hi = levels
                        .iter()
                        .map(|l| l[i].bounds[1][d].clone())
                        .max()
                        .unwrap();
                    (lo, hi, i)
                })
                .collect();
            spans.sort();
            let mut left = spans[0].1.clone();
            for k in 1..spans.len() {
                let right = &spans[k].0;
                if &left < right {
                    let candidate = (
                        right - &left,
                        d,
                        (&left + right) / n(2),
                        spans[..k].iter().map(|s| s.2).collect::<Vec<_>>(),
                    );
                    if best.as_ref().is_none_or(|b| &candidate > b) {
                        best = Some(candidate)
                    }
                }
                left = left.max(spans[k].1.clone());
            }
        }
        let (_, d, q, a) = best.ok_or("indeterminate: no common slot separator")?;
        let b = ids.into_iter().filter(|i| !a.contains(i)).collect();
        let (mut l, mut r) = (region.clone(), region);
        l.bounds[1][d] = q.clone();
        r.bounds[0][d] = q;
        stack.extend([(l, a), (r, b)]);
    }
    Ok(slots)
}
