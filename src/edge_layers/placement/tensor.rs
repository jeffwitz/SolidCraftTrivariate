use super::profiles::Profiles;
use super::*;
use crate::{
    exact::{
        spline_tensor,
        vector::{add_scaled, encode_controls, lerp, NetError},
    },
    nurbs_volume::WideNurbsVolume,
};

pub(super) const OVERFLOW: &str = "layer net exceeds signed 128-bit storage";

pub(super) struct Axis {
    pub(super) degree: usize,
    pub(super) breaks: Vec<usize>,
    pub(super) sites: Vec<Q>,
    knots: Vec<Ratio>,
}

fn segment(c: &Cell, a: usize, i: usize) -> Edge {
    [c[i], c[i | (1 << a)]]
}

impl Axis {
    pub(super) fn new(c: &Cell, a: usize, p: &Profiles) -> Self {
        let mut degree = 1;
        let mut breaks = Set::from([0, 3]);
        for i in 0..8 {
            if i & (1 << a) != 0 {
                continue;
            }
            let edge = segment(c, a, i);
            if p.angular.contains_key(&key(edge)) {
                degree = 3;
            }
            for (end, v) in edge.into_iter().enumerate() {
                if let Some(arc) = p.arcs.get(&(key(edge), v)) {
                    degree = degree.max(arc.len() - 1);
                    breaks.insert(1 + end);
                }
            }
        }
        let breaks: Vec<_> = breaks.into_iter().collect();
        let station = |i| [0, 1, p.denominator - 1, p.denominator][i];
        let mut sites = vec![Q::zero()];
        let mut knots = vec![Ratio::zero(); degree + 1];
        for b in breaks.windows(2) {
            for k in 1..=degree {
                sites.push(fraction(
                    station(b[0]) * (degree - k) as i64 + station(b[1]) * k as i64,
                    p.denominator * degree as i64,
                ));
                knots.push(Ratio::new(station(b[1]).into(), p.denominator.into()).unwrap());
            }
        }
        knots.push(Ratio::one());
        Self {
            degree,
            breaks,
            sites,
            knots,
        }
    }

    /// Degree-elevate the homogeneous meridian, never its Cartesian
    /// control polygon. A straight bevel and a round may share one line.
    pub(super) fn profile<'a>(&self, line: &'a [H]) -> Result<std::borrow::Cow<'a, [H]>> {
        if line.len() == self.degree + 1 {
            return Ok(line.into());
        }
        Ok(bezier::elevate(line, self.degree)?.into())
    }

    /// The contact lines are interior knots, including on an edge crossed
    /// at both ends. Straight pieces may have additional knots from peers.
    fn delta(&self, e: Edge, p: &Profiles) -> Result<Option<Vec<H>>> {
        let [left, right] = e.map(|v| p.arcs.get(&(key(e), v)));
        if left.is_none() && right.is_none() {
            return Ok(None);
        }
        let lo = left.map(|l| self.profile(l)).transpose()?;
        let hi = right.map(|r| self.profile(r)).transpose()?;
        let (left, right) = (lo.as_deref(), hi.as_deref());
        if p.angular.contains_key(&key(e)) {
            return Err("overlapping angular and transverse bands");
        }
        let [x, y] = e.map(|v| lift(&p.vertices[v]));
        let a = left.map_or(&x, |arc| arc.last().unwrap());
        let b = right.map_or(&y, |arc| arc.last().unwrap());
        let start = if left.is_some() {
            fraction(1, p.denominator)
        } else {
            Q::zero()
        };
        let end = if right.is_some() {
            fraction(p.denominator - 1, p.denominator)
        } else {
            Q::one()
        };
        let mut controls = vec![x.clone()];
        for (i, pair) in self.breaks.windows(2).enumerate() {
            for j in 1..=self.degree {
                let t = &self.sites[i * self.degree + j];
                let value = match (pair[0], pair[1], left, right) {
                    (0, 1, Some(l), _) => l[j].clone(),
                    (2, 3, _, Some(r)) => r[self.degree - j].clone(),
                    _ => lerp(a, b, &((t - &start) / (&end - &start))),
                };
                controls.push(value);
            }
        }
        Ok(Some(
            controls
                .iter()
                .zip(&self.sites)
                .map(|(h, t)| {
                    let base = lerp(&x, &y, t);
                    from_fn(|k| &h[k] - &base[k])
                })
                .collect(),
        ))
    }
}

fn parent(
    id: usize,
    c: &Cell,
    p: &Profiles,
    curves: &mut sweep::Curves,
) -> Result<WideNurbsVolume> {
    let axes = from_fn::<_, 3, _>(|a| Axis::new(c, a, p));
    let shape = axes.each_ref().map(|a| a.sites.len());
    let degrees = axes.each_ref().map(|a| a.degree);
    let mut edits = vec![];
    let mut bows = vec![];
    for (a, axis) in axes.iter().enumerate() {
        for i in 0..8 {
            if i & (1 << a) == 0 {
                if let Some(b) = sweep::Bow::new(*c, a, i, p, &axes, curves)? {
                    bows.push(b);
                }
                if let Some(delta) = axis.delta(segment(c, a, i), p)? {
                    edits.push((a, i, delta));
                }
            }
        }
    }
    let corners = c.map(|v| lift(&p.vertices[v]));
    let mut net = vec![];
    for at in spline_tensor::coordinates(shape) {
        let t = from_fn::<_, 3, _>(|a| &axes[a].sites[at[a]]);
        let w = |i: usize, a: usize| {
            if i & (1 << a) == 0 {
                Q::one() - t[a]
            } else {
                t[a].clone()
            }
        };
        let mut h = spline_tensor::trilinear(&corners, t);
        // Tensor Boolean sum of the shared edge corrections. Each
        // correction vanishes at both ends, so traces commute with
        // restriction and no neighbouring volume is repartitioned.
        for &(a, i, ref delta) in &edits {
            let coeff = w(i, (a + 1) % 3) * w(i, (a + 2) % 3);
            add_scaled(&mut h, &delta[at[a]], &coeff);
        }
        for b in &bows {
            b.apply(&mut h, at, &w);
        }
        net.push(h);
    }
    cap::extend(*c, &axes, p, shape, &mut net)?;
    let controls = encode_controls(&net, [0; 3]).map_err(|e| match e {
        NetError::Overflow => OVERFLOW,
        other => other.message(),
    })?;
    Ok(WideNurbsVolume {
        id: format!("layer_view_{id}"),
        degrees,
        shape,
        knots: axes.map(|a| a.knots),
        controls,
    })
}

pub(super) fn parents(s: &Stock, p: &Profiles) -> Result<Vec<WideNurbsVolume>> {
    let mut curves = sweep::Curves::default();
    s.view
        .cells
        .iter()
        .enumerate()
        .map(|(i, c)| parent(i, c, p, &mut curves))
        .collect()
}

/// Relaxation changes only the coordinates of the returned sites. Profiles,
/// stations, charts and angular supports are fixed throughout that pass.
/// One parent consumes only its eight site coordinates. Invalidate the
/// complete star of every moved site, even on a partial interface.
pub(super) fn refresh(
    s: &Stock,
    p: &Profiles,
    nets: &mut [WideNurbsVolume],
    moved: &Set<usize>,
) -> Result<()> {
    if !p.charts.is_empty() || nets.len() != s.view.cells.len() {
        return Err("invalid relaxation refresh");
    }
    let mut curves = sweep::Curves::default();
    for (i, c) in s.view.cells.iter().enumerate() {
        if c.iter().any(|id| moved.contains(id)) {
            nets[i] = parent(i, c, p, &mut curves)?;
        }
    }
    Ok(())
}
