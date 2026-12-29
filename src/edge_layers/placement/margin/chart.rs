use super::*;

fn frame(p: &Parent) -> Result<[Point3; 3]> {
    let v = |index: usize| {
        let q = &p.controls[index];
        from_fn(|j| Q::new(q[j].into(), q[3].into()))
    };
    let y = support::unit(difference(&v(2), &v(0)))?;
    let z = support::unit(difference(&v(1), &v(0)))?;
    if !dot(&y, &z).is_zero() {
        return Err("oblique transverse directions");
    }
    Ok([cross(&y, &z), y, z])
}

impl Chart {
    fn new(frame: &[Point3; 3], p: &Parent) -> Result<Self> {
        if p.degrees[1..] != [1, 1]
            || p.domain().map_err(|_| "invalid sweep domain")? != [unit(); 3]
            || crate::exact::spline::interior_knots(
                p.degrees[0],
                &p.knots[0].iter().copied().map(rational).collect::<Vec<_>>(),
            )
            .iter()
            .any(|(_, m)| *m != p.degrees[0])
        {
            return Err("unresolved longitudinal pieces");
        }
        let mut rows = [vec![vec![]], vec![vec![], vec![]], vec![vec![], vec![]]];
        for xy in p.controls.chunks_exact(4) {
            let mut first = None;
            for (j, h) in xy.iter().enumerate() {
                if h[3] <= 0 {
                    return Err("nonpositive section weight");
                }
                let pt = from_fn(|i| Q::new(h[i].into(), h[3].into()));
                let [x, y, z] = frame.each_ref().map(|n| dot(&pt, n));
                if first.replace(x.clone()).is_some_and(|s| s != x) {
                    return Err("nonplanar transverse station");
                }
                if j == 0 {
                    rows[0][0].push(x);
                }
                if j % 2 == 0 {
                    rows[1][j / 2].push(y)
                } else if rows[1][j / 2].last() != Some(&y) {
                    return Err("skew section ordinate");
                }
                if j < 2 {
                    rows[2][j].push(z)
                } else if rows[2][j - 2].last() != Some(&z) {
                    return Err("skew section ordinate");
                }
            }
        }
        if rows[0][0].windows(2).any(|p| p[1] <= p[0])
            || rows[1..]
                .iter()
                .any(|a| a[0].iter().zip(&a[1]).any(|(l, h)| l >= h))
        {
            return Err("nonpositive section interval");
        }
        Ok(Self { rows })
    }
    pub(super) fn xyz(&self, at: [usize; 3]) -> Point3 {
        from_fn(|i| self.rows[i][if i == 0 { 0 } else { at[i] }][at[0]].clone())
    }
    pub(super) fn rank(&self, k: usize, end: bool) -> usize {
        if end {
            self.rows[k].len() - 1
        } else {
            0
        }
    }
    pub(super) fn cut(&self, k: usize, front: bool, level: usize) -> usize {
        if front {
            self.rows[k].len() - 1 - level
        } else {
            level
        }
    }
}

impl Grid {
    pub(super) fn read(ps: &[Parent], d: Q) -> Result<(Self, Vec<Chart>)> {
        let frame = frame(ps.first().ok_or("empty margin source")?)?;
        let charts = ps
            .iter()
            .map(|p| Chart::new(&frame, p))
            .collect::<Result<Vec<_>>>()?;
        let limits = from_fn(|i| {
            let all = charts.iter().flat_map(|c| c.rows[i].iter().flatten());
            [
                all.clone().min().unwrap().clone(),
                all.max().unwrap().clone(),
            ]
        });
        Ok((
            Self {
                frame,
                limits,
                jobs: Map::new(),
                guards: Map::new(),
                reach: fraction(3, 1) * &d,
                widest: d,
            },
            charts,
        ))
    }
    pub(super) fn world(&self, point: &Point3) -> Point3 {
        from_fn(|i| {
            crate::exact::vector::dot3_borrowed(
                self.frame.each_ref().map(|e| &e[i]),
                point.each_ref(),
            )
        })
    }
    // A guide must miss *all* neighboring sections, including those
    // ending at T junctions. Keep its three intervals, shortening the
    // guide only when the closest interior control demands it.
    pub(super) fn limit_reach(&mut self, charts: &[Chart]) -> Result<()> {
        for &(k, top) in self.guards.keys() {
            let end = &self.limits[k][top as usize];
            let mut width = (&self.limits[k][1] - &self.limits[k][0])
                / fraction(
                    if self.guards.contains_key(&(k, !top)) {
                        2
                    } else {
                        1
                    },
                    1,
                );
            for row in charts.iter().flat_map(|c| &c.rows[k]) {
                if row.iter().all(|v| v == end) {
                    continue;
                }
                let dist = row
                    .iter()
                    .map(|v| (v - end) * inward(top))
                    .min()
                    .ok_or("missing transverse guide")?;
                width = width.min(dist);
            }
            if width <= self.widest {
                return Err("contact intersects another section");
            }
            if self.reach >= width {
                self.reach = (&width + &self.widest) / fraction(2, 1);
            }
        }
        Ok(())
    }
    pub(super) fn setback(&self, d: &Q) -> Q {
        (fraction(3, 2) * d).min((d + &self.reach) / fraction(2, 1))
    }

    pub(super) fn stations(&self, chart: &mut Chart) -> Result<()> {
        for (&(k, top), &complete) in &self.guards {
            let outer = &self.limits[k][top as usize];
            let legal = |x: &Q| (x - outer) * inward(top) > self.reach;
            let at = &chart.rows[k][chart.rank(k, top)];
            if at.iter().all(legal) {
                continue;
            }
            if !at.iter().all(|v| v == outer)
                || !chart.rows[k][chart.rank(k, !top)].iter().all(legal)
            {
                return Err("insufficient free margin");
            }
            let stop = if top { chart.rows[k].len() - 2 } else { 1 };
            if chart.rows[k].len() > 2 && !chart.rows[k][stop].iter().all(legal) {
                return Err("intersecting opposite margins");
            }
            let pos_high = chart.rows[k].len() - 1;
            for i in 1..=3 {
                if i == 3 || complete {
                    let cut = outer + inward(top) * &self.reach * fraction(i, 3);
                    let pos = if top {
                        pos_high
                    } else {
                        chart.rows[k].len() - 1
                    };
                    chart.rows[k].insert(pos, vec![cut; chart.rows[0][0].len()]);
                }
            }
        }
        Ok(())
    }
}
