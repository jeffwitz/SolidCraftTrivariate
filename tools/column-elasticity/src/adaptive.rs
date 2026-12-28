//! A two-grid stress-change indicator, not an a posteriori bound.
use super::*;
use element::Sample;
use solve::Solution;

pub struct Field {
    pub cells: Vec<Cell>,
    pub patches: Vec<cubic::Patch>,
    pub slabs: Vec<Slab>,
    pub solution: Solution,
}
pub struct Slab {
    pub grid: shoulder::Knots,
    pub offset: usize,
    pub n: usize,
    pub z: [f64; 2],
}

impl Field {
    pub(crate) fn at(
        &self,
        i: usize,
        s: &Sample,
        k: usize,
        t: f64,
    ) -> Result<([f64; 3], [f64; 9])> {
        let slab = &self.slabs[k];
        let h = slab.z[1] - slab.z[0];
        let mut u = [0.; 3];
        let mut grad = [[0.; 3]; 3];
        for (j, [b, d]) in cubic::values(slab.grid, t).into_iter().enumerate() {
            if b == 0. && d == 0. {
                continue;
            }
            for (&p, &[dx, dy, v]) in self.patches[i].ids.iter().zip(&s.basis) {
                let id = *self
                    .solution
                    .nodes
                    .get(&(slab.offset + j, p))
                    .ok_or("absent material")?;
                for r in 0..3 {
                    let a = self.solution.displacement[id + r];
                    u[r] += a * b * v;
                    grad[r][0] += a * b * dx;
                    grad[r][1] += a * b * dy;
                    grad[r][2] += a * d * v / h;
                }
            }
        }
        let [mu, lambda] = self.solution.lame;
        let trace = grad[0][0] + grad[1][1] + grad[2][2];
        let stress: [f64; 9] = std::array::from_fn(|m| {
            let (r, c) = (m / 3, m % 3);
            mu * (grad[r][c] + grad[c][r]) + if r == c { lambda * trace } else { 0. }
        });
        if u.iter().chain(&stress).any(|x| !x.is_finite()) {
            return Err("nonfinite field".into());
        }
        Ok((u, stress))
    }

    pub fn report(&self, body: &WideNurbsBody, parent: &str, xyz: [f64; 3]) -> Result<()> {
        let c = self
            .cells
            .iter()
            .position(|c| {
                body.parents[c.parent].id == parent
                    && (0..2).all(|d| real(&c.uv[d][0]) <= xyz[d] && xyz[d] <= real(&c.uv[d][1]))
                    && real(&c.z[0]) <= xyz[2]
                    && xyz[2] <= real(&c.z[1])
            })
            .ok_or("probe outside parent")?;
        let uv = [0, 1].map(|d| {
            let [a, b] = self.cells[c].uv[d].each_ref().map(real);
            (xyz[d] - a) / (b - a)
        });
        let s = self.patches[c].sample(uv)?;
        let (k, l) = self
            .slabs
            .iter()
            .enumerate()
            .find(|(_, l)| {
                l.z[0] <= xyz[2]
                    && xyz[2] <= l.z[1]
                    && real(&self.cells[c].z[0]) <= l.z[0]
                    && l.z[1] <= real(&self.cells[c].z[1])
            })
            .ok_or("probe outside slab")?;
        let (u, stress) = self.at(c, &s, k, (xyz[2] - l.z[0]) / (l.z[1] - l.z[0]))?;
        eprintln!(
            "sample {:?} {:?} {:?}",
            [s.xy[0], s.xy[1], xyz[2]],
            u,
            stress
        );
        Ok(())
    }
}

fn stations(n: usize) -> impl Iterator<Item = f64> {
    // Resolve both sides of each interior cell, including narrow corners.
    (0..n).flat_map(move |i| [0.05, 0.5, 0.95].map(|x| (i as f64 + x) / n as f64))
}

fn scores(coarse: &Field, fine: &Field) -> Result<Vec<f64>> {
    let mut scores = vec![0.; fine.cells.len()];
    for (i, p) in fine.patches.iter().enumerate() {
        let c = &fine.cells[i];
        let mut peak: f64 = 0.;
        for u in stations(p.n[0]) {
            for v in stations(p.n[1]) {
                let s = p.sample([u, v])?;
                let r = coarse.patches[i].sample([u, v])?;
                for (k, l) in fine.slabs.iter().enumerate() {
                    if l.z[0] < real(&c.z[0]) || l.z[1] > real(&c.z[1]) {
                        continue;
                    }
                    for t in stations(l.n) {
                        let a = coarse.at(i, &r, k, t)?.1;
                        let b = fine.at(i, &s, k, t)?.1;
                        let change = a
                            .into_iter()
                            .zip(b)
                            .map(|(x, y)| (x - y).powi(2))
                            .sum::<f64>();
                        if !change.is_finite() {
                            return Err("invalid stress change".into());
                        }
                        peak = peak.max(change);
                    }
                }
            }
        }
        scores[i] = peak;
    }
    Ok(scores)
}

fn mark(scores: &[f64]) -> BTreeSet<usize> {
    let mut target = 0.5 * scores.iter().sum::<f64>();
    let mut rank = (0..scores.len()).collect::<Vec<_>>();
    rank.sort_by(|&a, &b| scores[b].total_cmp(&scores[a]));
    let mut marked = BTreeSet::new();
    for i in rank {
        if target <= 0. {
            break;
        }
        target -= scores[i];
        marked.insert(i);
    }
    marked
}

pub fn refine(body: &WideNurbsBody, h: f64) -> Result<Field> {
    let coarse = solve::refined(body, h, &BTreeSet::new())?;
    let fine = solve::refined(body, h * (2. / 3.), &BTreeSet::new())?;
    let changes = scores(&coarse, &fine)?;
    let marked = mark(&changes);
    for &i in &marked {
        let c = &fine.cells[i];
        eprintln!(
            "refine {} {:?} peak_change_MPa={}",
            body.parents[c.parent].id,
            c.uv.each_ref().map(|r| r.each_ref().map(real)),
            changes[i].sqrt()
        );
    }
    if marked.is_empty() {
        return Ok(fine);
    }
    drop(coarse);
    drop(fine);
    solve::refined(body, h * (2. / 3.), &marked)
}

#[test]
fn bulk_selection_is_deterministic() {
    assert!(mark(&[0., 0.]).is_empty());
    assert_eq!(mark(&[4., 5., 4., 3.]), BTreeSet::from([0, 1]));
    assert_eq!(mark(&[1., 3., 1.]), BTreeSet::from([1]));
}
