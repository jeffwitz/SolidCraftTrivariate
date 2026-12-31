//! Resolve adjacent tangent carriers using original sketch identities.
//! A closing contact keeps both endpoints. For an enclosed circular arc
//! the support centre may move only inside the full radial certificate.
use super::{radii::Envelope, BTreeMap, BTreeSet, Point, Result, Q};
use crate::{
    curved_skeleton::{euclid as pos, Loop, Span},
    exact::planar::{cross2, dot, sub},
    tolerance::COLUMN_RELATIVE,
};
use num_traits::{One, Signed, Zero};

fn jet(span: &Span, head: bool) -> Point {
    let n = span.controls.len();
    let (a, b) = if head { (0, 1) } else { (n - 1, n - 2) };
    sub(&pos(&span.controls[b]), &pos(&span.controls[a]))
}
fn norm(p: &Point) -> Q {
    dot(p, p)
}

// An exact common tangent of an arc and its neighbour determines a
// unique centre on the perpendicular bisector of the endpoint chord.
// D is proportional to the prescribed tangent. Scale by powers of two
// to avoid a fast clock. The three weights are |H|², |H.D| and |D|².
fn directed(
    s: &Span,
    head: bool,
    mut d: Point,
    center: Point,
    env: &mut Envelope,
) -> Result<Option<Span>> {
    if s.controls.len() != 3 {
        return Ok(None);
    }
    let a = pos(&s.controls[0]);
    let b = pos(&s.controls[2]);
    let h = sub(&b, &a);
    let hd = dot(&h, &d);
    let area = cross2(&h, &d);
    if hd.is_zero() || area.is_zero() {
        return Ok(None);
    }
    let slope = if head { -&hd / &area } else { &hd / &area };
    if !slope.is_positive() {
        return Ok(None);
    }
    let two = Q::one() + Q::one();
    let hh = norm(&h);
    while norm(&d) > &two * &hh {
        d = d.map(|v| v / &two);
    }
    while norm(&d) * &two < hh {
        d = d.map(|v| v * &two);
    }
    let Some(c) = env.tangent(&s.entity_id, center, &a, &b, &slope)? else {
        return Ok(None);
    };
    let pole = [0, 1]
        .map(|i| &a[i] + (&h[i] + if i == 0 { h[1].clone() } else { -&h[0] } / &slope) / &two);
    let radial = sub(&a, &c);
    if !dot(&radial, &sub(&pole, &a)).is_zero() {
        return Err("tangent pole identity");
    }
    let xyw = |p: &Point, w: Q| [&p[0] * &w, &p[1] * &w, w];
    let mut result = s.clone();
    result.controls = vec![
        xyw(&a, hh),
        xyw(&pole, dot(&d, &h).abs()),
        xyw(&b, norm(&d)),
    ];
    if !cross2(&d, &jet(&result, head)).is_zero() {
        return Err("tangent recovery failed");
    }
    Ok(Some(result))
}

// A saved coincidence is a statement about a specific pair of
// adjacent entities. Resolving the two names precedes any use of jets.
#[derive(Clone, Debug)]
pub(crate) struct Joint {
    pub curves: [String; 2],
    pub at: Point,
    pub apex: bool,
    pub exact: bool,
}

impl Joint {
    fn matches(&self, a: &Span, b: &Span) -> bool {
        let [x, y] = &self.curves;
        ((x == &a.entity_id && y == &b.entity_id) || (x == &b.entity_id && y == &a.entity_id))
            && pos(&b.controls[0]) == self.at
            && pos(a.controls.last().unwrap()) == self.at
    }

    pub(crate) fn check(&self, loops: &[Loop]) -> Result<()> {
        for l in loops {
            for j in 0..l.spans.len() {
                let (s, t) = (&l.spans[j], &l.spans[(j + 1) % l.spans.len()]);
                if self.matches(s, t) && self.check_pair(s, t)? {
                    return Ok(());
                }
            }
        }
        Err("unresolved sketch tangency after placement")
    }

    fn check_pair(&self, a: &Span, b: &Span) -> Result<bool> {
        let (apex, exact) = measure(a, b)?;
        Ok(self.apex == apex && self.exact == exact)
    }
}

fn measure(a: &Span, b: &Span) -> Result<(bool, bool)> {
    let (u, v) = (jet(a, false), jet(b, true));
    let residual = cross2(&u, &v);
    let dp = dot(&u, &v);
    let eps = Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    );
    if dp.is_zero() || residual.pow(2) > eps.pow(2) * norm(&u) * norm(&v) {
        return Err("adjacent tangent disagrees with saved arc");
    }
    Ok((dp.is_positive(), residual.is_zero()))
}

#[derive(Default)]
pub(super) struct Guides {
    pub pairs: BTreeSet<[String; 2]>,
    pub centres: BTreeMap<String, Point>,
}

impl Guides {
    // At a cusp only an exact tangent of the final spans can be
    // certified. For a smooth continuation retain the measured residual.
    fn apply(&self, l: &mut Loop, j: usize, env: &mut Envelope) -> Result<Option<Joint>> {
        let k = (j + 1) % l.spans.len();
        let mut curves = [l.spans[j].entity_id.clone(), l.spans[k].entity_id.clone()];
        curves.sort();
        if !self.pairs.contains(&curves) {
            return Ok(None);
        }
        let (apex, exact) = measure(&l.spans[j], &l.spans[k])?;
        let at = pos(&l.spans[k].controls[0]);
        if apex && !exact {
            // Keep already exact arcs whenever the other side can
            // take the correction within its existing enclosure.
            let mut candidates = [
                (j, false, jet(&l.spans[k], true)),
                (k, true, jet(&l.spans[j], false)),
            ];
            candidates.sort_by_key(|(i, _, _)| !env.by_arc.contains_key(&l.spans[*i].entity_id));
            for (idx, head, d) in candidates {
                let s = &l.spans[idx];
                let Some(center) = self.centres.get(&s.entity_id) else {
                    continue;
                };
                if l.spans
                    .iter()
                    .filter(|p| p.entity_id == s.entity_id)
                    .count()
                    != 1
                {
                    continue;
                }
                if let Some(aligned) = directed(s, head, d, center.clone(), env)? {
                    l.spans[idx] = aligned;
                    break;
                }
            }
            if measure(&l.spans[j], &l.spans[k])? != (true, true) {
                return Err("cannot restore a declared closing tangent within the profile bound");
            }
        }
        Ok(Some(Joint {
            curves,
            at,
            apex,
            exact: apex || exact,
        }))
    }

    pub fn restore(
        &self,
        loops: &mut [Loop],
        active: &[bool],
        env: &mut Envelope,
    ) -> Result<Vec<Joint>> {
        let mut records = vec![];
        if self.pairs.is_empty() {
            return Ok(records);
        }
        for (l, on) in loops.iter_mut().zip(active) {
            if !on {
                continue;
            }
            for j in 0..l.spans.len() {
                if let Some(row) = self.apply(l, j, env)? {
                    records.push(row)
                }
            }
        }
        for r in &mut records {
            if !r.apex {
                // Both adjacent declarations can constrain the same fitted
                // arc. Record its measured status only after all edits.
                for path in loops.iter() {
                    for j in 0..path.spans.len() {
                        let (s, t) = (&path.spans[j], &path.spans[(j + 1) % path.spans.len()]);
                        if r.matches(s, t) {
                            r.exact = measure(s, t)?.1;
                        }
                    }
                }
            }
            r.check(loops)?;
        }
        Ok(records)
    }
}
