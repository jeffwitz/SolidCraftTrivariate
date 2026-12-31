//! Solve paired contact points together. The construction circle is a
//! witness to design intent. Only a selected, complete material circle
//! with exactly matching support in the normalized frame can act on it.
use super::*;
use crate::{exact::polynomial::rational_sqrt, section_patches::solidcraft_columns::Tangency};

#[derive(Clone, Debug)]
pub(super) struct Target {
    pub(super) previous: String,
    pub(super) next: String,
    pub(super) line: String,
    pub(super) guide: String,
    pub(super) center: P,
    pub(super) radius: Q,
    pub(super) local2: Q,
    pub(super) before: P,
}

impl Target {
    pub(super) fn permits(&self, x: &P) -> bool {
        norm(&planar::sub(x, &self.before)) <= &self.local2 * relative().pow(2)
            && norm(&planar::sub(x, &self.center)) == self.radius.pow(2)
    }
}

pub(super) type Targets = BTreeMap<Corner, Target>;

fn resolve(l: &Loop, j: usize, k: usize, hint: &Tangency) -> Result<Option<Target>> {
    let Some([a, b, d]) = contact::neighbours(l, j) else {
        return Ok(None);
    };
    let i = (j + 1) % l.spans.len();
    let v = planar::sub(&b, &hint.center);
    let far = if j == k { &a } else { &d };
    let u = planar::sub(far, &b);
    let local2 = hint
        .radius
        .pow(2)
        .min(norm(&planar::sub(&a, &b)))
        .min(norm(&planar::sub(&d, &b)));
    let budget = relative().pow(2) * &local2;
    // The projected foot is on the infinite line. A distant tangency
    // must not take ownership of an endpoint of the finite segment.
    if planar::dot(&u, &v).pow(2) > &budget * norm(&u)
        || (norm(&v) - hint.radius.pow(2)).pow(2)
            > Q::from_integer(9.into()) * &budget * hint.radius.pow(2)
    {
        return Ok(None);
    }
    Ok(Some(Target {
        previous: l.spans[j].entity_id.clone(),
        next: l.spans[i].entity_id.clone(),
        line: hint.line.clone(),
        guide: hint.guide.clone(),
        center: hint.center.clone(),
        radius: hint.radius.clone(),
        local2,
        before: b,
    }))
}

/// A guide on the interior of a finite line is not a request to
/// displace either endpoint. Keep both identities until the height
/// overlay proves the material lies on both sides of the circular wall.
#[derive(Default)]
pub(super) struct Guides {
    pub(super) endpoints: Targets,
    pub(super) interior: Vec<Interior>,
    pub(super) origins: BTreeMap<(String, String), Vec<lineage::Origin>>,
}

pub(super) struct Interior {
    pub(super) disk: usize,
    pub(super) center: P,
    pub(super) radius: Q,
    pub(super) local2: Q,
    pub(super) at: P,
    pub(super) line: String,
    pub(super) guide: String,
    pub(super) arcs: BTreeSet<String>,
}

impl Interior {
    pub(super) fn exact(&self) -> bool {
        norm(&foot::radial(self)) == self.radius.pow(2)
    }
}

fn interior(s: &Span, disk: usize, circle: &Loop, hint: &Tangency) -> Option<Interior> {
    let [a, b] = ends(s);
    let direction = planar::sub(&b, &a);
    let length2 = norm(&direction);
    if length2.is_zero() {
        return None;
    }
    let t = planar::dot(&planar::sub(&hint.center, &a), &direction) / length2;
    if t <= Q::zero() || t >= Q::one() {
        return None;
    }
    let at = planar::lerp(&a, &b, &t);
    let local2 = hint
        .radius
        .pow(2)
        .min(norm(&planar::sub(&a, &at)))
        .min(norm(&planar::sub(&b, &at)));
    Some(Interior {
        disk,
        center: hint.center.clone(),
        radius: hint.radius.clone(),
        local2,
        at,
        line: hint.line.clone(),
        guide: hint.guide.clone(),
        arcs: circle.spans.iter().map(|s| s.entity_id.clone()).collect(),
    })
}

pub(super) fn collect(loops: &[Loop], ids: &[usize], history: &[Feature]) -> Result<Guides> {
    let mut targets = Guides::default();
    if history.iter().all(|f| f.tangencies.is_empty()) {
        return Ok(targets);
    }
    let active: Vec<_> = history
        .iter()
        .flat_map(|f| f.selected.iter().copied())
        .collect();
    if active.len() != loops.len() || ids.len() != loops.len() {
        return Err("unresolved profile ownership for tangent guides".into());
    }
    let disks: Vec<_> = loops
        .iter()
        .enumerate()
        .filter(|(i, _)| active[*i])
        .filter_map(|(i, l)| contact::disk(l).map(|d| (i, d)))
        .collect();
    for (i, l) in loops.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let f = &history[ids[i]];
        for hint in &f.tangencies {
            let Some(k) = l.spans.iter().position(|s| s.entity_id == hint.line) else {
                continue;
            };
            let mut candidates = disks.iter().filter(|(index, (o, r2))| {
                let other = &history[ids[*index]];
                *o == hint.center
                    && *r2 == hint.radius.pow(2)
                    && f.z[0] < other.z[1]
                    && other.z[0] < f.z[1]
            });
            let Some((index, _)) = candidates.next() else {
                continue;
            };
            if candidates.next().is_some() {
                return Err("multiple active disks match the tangent guide".into());
            }
            targets
                .origins
                .entry((hint.line.clone(), hint.guide.clone()))
                .or_default()
                .push(lineage::Origin {
                    line: (i, k),
                    disk: *index,
                });
            let inside = interior(&l.spans[k], *index, &loops[*index], hint);
            if inside.as_ref().is_some_and(Interior::exact) {
                targets.interior.extend(inside);
                continue;
            }
            // Projection of a rounded endpoint can fall just inside
            // the finite line. Complete the endpoint check first.
            let previous = targets.endpoints.len();
            for j in [(k + l.spans.len() - 1) % l.spans.len(), k] {
                if let Some(target) = resolve(l, j, k, hint)? {
                    if targets.endpoints.insert((i, j), target).is_some() {
                        return Err("multiple tangent guides at the same endpoint".into());
                    }
                }
            }
            if targets.endpoints.len() == previous {
                targets.interior.extend(inside);
            }
        }
    }
    Ok(targets)
}

// A tangent of two oriented disks has a common unit normal n.
// n.(c1-c0) = r0 - sign*r1. Do not round the discriminant.
fn bitangent(a: &Target, b: &Target) -> Result<Option<[P; 2]>> {
    let v = planar::sub(&b.center, &a.center);
    let vv = norm(&v);
    if vv.is_zero() {
        return Ok(None);
    }
    let normal = [-&v[1], v[0].clone()];
    let mut result = None;
    for r in [b.radius.clone(), -&b.radius] {
        let t = &a.radius - &r;
        let Some(m) = rational_sqrt(&(&vv - t.pow(2))) else {
            continue;
        };
        if m.is_zero() {
            continue;
        }
        for m in [m.clone(), -m] {
            let n = [0, 1].map(|i| (&v[i] * &t + &normal[i] * &m) / &vv);
            let x = [0, 1].map(|i| &a.center[i] + &a.radius * &n[i]);
            let y = [0, 1].map(|i| &b.center[i] + &r * &n[i]);
            if a.permits(&x) && b.permits(&y) {
                if result.replace([x, y]).is_some() {
                    return Err("ambiguous common tangent".into());
                }
            }
        }
    }
    Ok(result)
}

pub(super) fn exact(loops: &[Loop], targets: &Targets) -> Result<BTreeMap<Corner, (P, Q)>> {
    let mut updates = BTreeMap::new();
    for (&(i, j), a) in targets {
        let k = (j + 1) % loops[i].spans.len();
        let Some(b) = targets.get(&(i, k)) else {
            continue;
        };
        if a.line != b.line || a.next != a.line || b.previous != b.line {
            continue;
        }
        let Some([x, y]) = bitangent(a, b)? else {
            continue;
        };
        for (u, p, t) in [(j, x, a), (k, y, b)] {
            if p != t.before {
                updates.insert((i, u), (p, t.local2.clone()));
            }
        }
    }
    Ok(updates)
}

// Recheck on final supports. Parameter values can change when a profile
// is rephased, but this assertion is in Cartesian coordinates.
pub(super) fn witnesses(loops: &[Loop], targets: &Targets) -> Result<Vec<GuideContact>> {
    let mut result = vec![];
    for (&(i, j), t) in targets {
        let [a, b, d] = contact::neighbours(&loops[i], j).ok_or("lost declared contact")?;
        if !t.permits(&b) {
            return Err("unresolved declared contact".into());
        }
        let v = planar::sub(&b, &t.center);
        let u = planar::sub(if t.line == t.previous { &a } else { &d }, &b);
        let dot = planar::dot(&u, &v);
        if dot.is_negative() || dot.pow(2) > relative().pow(2) * norm(&u) * norm(&v) {
            return Err("final segment lost its tangent envelope".into());
        }
        result.push(GuideContact {
            line: t.line.clone(),
            guide: t.guide.clone(),
            radius_bound_mm: None,
            exact: dot.is_zero(),
        });
    }
    Ok(result)
}

// Choose a quadrant origin for a complete circle, never for a trimmed
// sketch arc. Maximise clearance of the known contacts from the seams.
// These rational rotations come from the half-angle parametrisation.
// A change of phase never moves a point of the intended circumference.
pub(super) fn rotations(targets: &Targets) -> BTreeMap<P, P> {
    let mut groups = BTreeMap::<P, Vec<P>>::new();
    for t in targets.values() {
        groups
            .entry(t.center.clone())
            .or_default()
            .push(planar::sub(&t.before, &t.center));
    }
    groups
        .into_iter()
        .map(|(center, rays)| {
            let clearance = |[c, s]: &P| {
                rays.iter()
                    .map(|[u, v]| {
                        let a = (c * u + s * v).abs();
                        let b = (s * u - c * v).abs();
                        a.min(b).pow(2) / (u * u + v * v)
                    })
                    .min()
                    .expect("group with contact rays")
            };
            let rotations = [(0, 1), (1, 3), (1, 2), (1, 4), (2, 3)];
            let best = rotations
                .into_iter()
                .map(|(a, b)| {
                    let denominator = Q::from_integer((a * a + b * b).into());
                    [b * b - a * a, 2 * a * b].map(|n| Q::from_integer(n.into()) / &denominator)
                })
                .max_by_key(clearance)
                .unwrap();
            (center, best)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::Zero;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    fn target(center: P, r: i64, p: P) -> Target {
        Target {
            previous: String::from("first"),
            next: String::from("second"),
            line: String::from("first"),
            guide: String::from("construction"),
            center,
            radius: q(r),
            local2: q(r).pow(2),
            before: p,
        }
    }

    #[test]
    fn rational_common_supports_survive_rigid_and_scale_changes() {
        let mut seed = 0x5ab6_3e82_u32;
        for _ in 0..50 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            let d = 1 + i64::from(seed % 7);
            let small = 5 * (1 + i64::from((seed >> 5) % 4));
            let big = small + 3 * d;
            // The normal (3/5,4/5) is known
            // independently from the two integer right triangles.
            let span = 5 * d;
            let unit = 1 + i64::from((seed >> 16) % 8);
            for (c, s, scale) in [(5, 0, 1), (0, -5, unit), (-4, 3, unit + 2)] {
                let frame = |x: Q, y: Q| -> P {
                    [
                        q(37) + q(scale) * (q(c) * &x - q(s) * &y) / q(5),
                        q(-29) + q(scale) * (q(s) * x + q(c) * y) / q(5),
                    ]
                };
                let tangent = |x, r| frame(q(x) + q(3 * r) / q(5), q(4 * r) / q(5));
                let expected = [tangent(0, big), tangent(span, small)];
                let mut a = target(frame(q(0), q(0)), big * scale, expected[0].clone());
                let b = target(frame(q(span), q(0)), small * scale, expected[1].clone());
                assert_eq!(bitangent(&a, &b).unwrap(), Some(expected.clone()));
                let budget = relative() * &a.radius;
                a.before[0] += &budget / q(2);
                assert_eq!(bitangent(&a, &b).unwrap(), Some(expected));
                a.before[0] += &budget;
                assert_eq!(bitangent(&a, &b).unwrap(), None);
            }
        }
    }

    #[test]
    fn zero_length_and_coincident_carriers_are_not_a_segment() {
        let p = [Q::zero(), Q::one()];
        let a = target([q(0), q(0)], 1, p.clone());
        assert_eq!(bitangent(&a, &a).unwrap(), None);
        let b = target([q(0), q(2)], 1, p);
        assert_eq!(bitangent(&a, &b).unwrap(), None);
    }
}
