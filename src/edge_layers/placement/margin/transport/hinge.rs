//! A projected guide can meet two shorter ones. Preserve the hanging
//! line as an internal knot of the large chart, and split the affine
//! interface clocks at the last guide. Only the newly inserted row
//! on that side is given the incident trace. Other sides keep the
//! original restriction. Full exact interface validation follows.
use super::*;

struct Mate {
    link: usize,
    second: bool,
    output: usize,
    id: usize,
}
impl Mate {
    fn faces<'a>(&self, link: &'a VolumeInterface) -> (&'a BoundaryRegion, &'a BoundaryRegion) {
        if self.second {
            (&link.second, &link.first)
        } else {
            (&link.first, &link.second)
        }
    }
    fn side(&self, link: &VolumeInterface) -> (usize, bool, bool) {
        // output indexes the larger side. Flips are specified in the
        // parameter order of the first side after the optional swap.
        let o = link.orientation;
        let j = if o.swap { 1 - self.output } else { self.output };
        let u = if self.second { j } else { self.output };
        let flip = [o.flip_first, o.flip_second];
        (j, flip[u], flip[1 - u])
    }
}
type Cuts = Map<(usize, usize), (Ratio, Vec<Mate>)>;

fn collect(charts: &[Patch], g: &Grid, links: &[VolumeInterface]) -> Result<Cuts> {
    let lookup: Map<_, _> = charts
        .iter()
        .enumerate()
        .map(|(i, c)| (&c.parent.id, i))
        .collect();
    let mut cuts = Cuts::new();
    for (n, f) in links.iter().enumerate() {
        for second in [false, true] {
            let (r, t) = if second {
                (&f.second, &f.first)
            } else {
                (&f.first, &f.second)
            };
            let id = lookup[&r.parent_id];
            let c = &charts[id];
            if c.entries.is_empty() {
                continue;
            }
            for (output, k) in tangents(r.axis).into_iter().enumerate() {
                if c.parent.shape[k] != 2 || r.domain[output] == unit() {
                    continue;
                }
                let seed = at([0; 3], r.axis, end(c.parent.shape, r.axis, r.upper));
                let [a, b] = [0, 1].map(|i| c.get(at(seed, k, i)));
                if !(0..3).any(|l| g.limits[l].contains(&a[l]) != g.limits[l].contains(&b[l])) {
                    continue;
                }
                let x = r.domain[output]
                    .iter()
                    .copied()
                    .find(|v| !unit().contains(v))
                    .ok_or("missing hinge")?;
                let group = cuts.entry((id, k)).or_insert((x, vec![]));
                if x != group.0 {
                    return Err("multiple guide hinges");
                }
                group.1.push(Mate {
                    link: n,
                    second,
                    output,
                    id: lookup[&t.parent_id],
                });
            }
        }
    }
    Ok(cuts)
}

fn insert(c: &Patch, g: &Grid, p: &Parent, k: usize, t: Ratio) -> Result<(Parent, usize, Ratio)> {
    let mut limits = unit().map(rational);
    let mut l = 0;
    for top in [false, true] {
        let Some(slot) = c.entries.get(&(k, top)) else {
            continue;
        };
        let width = (c.get([0; 3])[slot.0].clone() - &c.get(at([0; 3], k, 1))[slot.0]).abs();
        if width <= g.reach {
            return Err("truncated hinge guide");
        }
        let gap = &g.reach / width;
        if top {
            limits[1] -= gap;
        } else {
            limits[0] += gap;
            l = 3;
        }
    }
    let [a, b] = limits;
    let x = rational(t);
    if x <= a || x >= b {
        return Err("hinge inside a contact strip");
    }
    let u = (&x - &a) / (b - a);
    let knot = parameter((fraction(l as i64, 1) + u) / fraction((p.shape[k] - 1) as i64, 1))?;
    let parent = p
        .insert_knot(k, knot, 1)
        .map_err(|_| "unrepresentable hinge")?;
    Ok((parent, l + 1, knot))
}
fn align(
    p: &mut Parent,
    k: usize,
    rank: usize,
    t: Ratio,
    links: &[VolumeInterface],
    mates: &[Mate],
    parents: &[Parent],
) -> Result<()> {
    let mut values = p
        .controls
        .iter()
        .map(|h| h.map(|n| Q::from_integer(n.into())))
        .collect::<Vec<_>>();
    let mut agreed = Map::new();
    for mate in mates {
        let link = &links[mate.link];
        let (r, other) = mate.faces(link);
        let b = &parents[mate.id];
        let (loc, reverse, flip) = mate.side(link);
        let u = 3 - k - r.axis;
        let j = tangents(other.axis)[loc];
        let v = 3 - j - other.axis;
        if p.shape[u] != b.shape[v]
            || other.domain != [unit(); 2]
            || r.domain[1 - mate.output] != unit()
        {
            return Err("unmatched hinge clocks");
        }
        let top = (r.domain[mate.output][1] == t) ^ reverse;
        for i in 0..p.shape[u] {
            let at_p = at(
                at(at([0; 3], r.axis, end(p.shape, r.axis, r.upper)), k, rank),
                u,
                i,
            );
            let at_b = at(
                at(
                    at([0; 3], other.axis, end(b.shape, other.axis, other.upper)),
                    j,
                    end(b.shape, j, top),
                ),
                v,
                end(b.shape, v, flip).abs_diff(i),
            );
            let h = b.controls[index(b.shape, at_b)];
            let id = index(p.shape, at_p);
            let scale = &values[id][3] / Q::from_integer(h[3].into());
            let proposed = h.map(|x| Q::from_integer(x.into()) * &scale);
            if agreed
                .insert(id, proposed.clone())
                .is_some_and(|p| p != proposed)
            {
                return Err("incompatible incident guide ordinates");
            }
            values[id] = proposed;
        }
    }
    *p = p
        .replace_controls_exact(&values)
        .map_err(|_| "unrepresentable hinge trace")?;
    Ok(())
}

fn retime(
    c: &Patch,
    k: usize,
    links: &mut Vec<VolumeInterface>,
    mates: &[Mate],
    m: Ratio,
    new: Ratio,
) -> Result<()> {
    for mate in mates {
        let part = &mut links[mate.link];
        let (loc, reverse, _) = mate.side(part);
        let [a, b] = if mate.second {
            [&mut part.second, &mut part.first]
        } else {
            [&mut part.first, &mut part.second]
        };
        let interval = &mut a.domain[mate.output];
        for value in interval.iter_mut() {
            if *value == m {
                *value = new;
            }
        }
        for top in [false, true] {
            let q = usize::from(top);
            if !c.entries.contains_key(&(k, top)) || interval[q] != unit()[q] {
                continue;
            }
            if c.entries.contains_key(&(k, !top)) {
                return Err("opposing guides at hinge");
            }
            let q2 = usize::from(top ^ reverse);
            let cut = [Ratio::new(3, 4)?, Ratio::new(1, 4)?];
            interval[q] = cut[q];
            b.domain[loc][q2] = cut[q2];
            let mut cap = part.clone();
            let [a, b] = if mate.second {
                [&mut cap.second, &mut cap.first]
            } else {
                [&mut cap.first, &mut cap.second]
            };
            a.domain[mate.output][1 - q] = cut[q];
            a.domain[mate.output][q] = unit()[q];
            b.domain[loc][1 - q2] = cut[q2];
            b.domain[loc][q2] = unit()[q2];
            links.push(cap);
            break;
        }
    }
    Ok(())
}

pub(super) fn adjust(
    charts: &[Patch],
    g: &Grid,
    parents: &mut [Parent],
    links: &mut Vec<VolumeInterface>,
) -> Result<()> {
    for ((id, k), (cut, mates)) in collect(charts, g, links)? {
        let c = &charts[id];
        let (mut p, rank, knot) = insert(c, g, &parents[id], k, cut)?;
        align(&mut p, k, rank, cut, links, &mates, parents)?;
        retime(c, k, links, &mates, cut, knot)?;
        parents[id] = p;
    }
    Ok(())
}
