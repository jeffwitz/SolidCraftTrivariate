//! Exact minimum span count over a finite dyadic product, not independent
//! per-cell refinements. A row choice constrains every crossing column.
use super::{Failure, ParentGrid};
use crate::exact::{section_bound::prism::Prism, spline};
use crate::tolerance::SHARED_MAX_KAPPA as LIMIT;

pub(super) const FACTORS: [usize; 5] = [1, 2, 4, 8, 16];
type Mask = u8;
const ALL: Mask = (1 << FACTORS.len()) - 1;

pub(super) struct Grid {
    pub shape: [usize; 2],
    pub cells: Vec<Prism>,
}

#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Choice(usize, Vec<usize>, Vec<usize>);

struct Search {
    // One column mask per (row, column, row factor).
    rows: Vec<Vec<[Mask; FACTORS.len()]>>,
    best: Option<Choice>,
    fuel: usize,
}

impl Search {
    fn visit(&mut self, chosen: &mut Vec<usize>, masks: &[Mask]) -> Result<(), Failure> {
        self.fuel = self.fuel.checked_sub(1).ok_or(Failure::SearchBudget)?;
        let i = chosen.len();
        let lower_rows = chosen.iter().sum::<usize>() + self.rows.len() - i;
        let cols = masks
            .iter()
            .map(|m| FACTORS[m.trailing_zeros() as usize])
            .collect::<Vec<_>>();
        let lower = lower_rows * cols.iter().sum::<usize>();
        // Depth-first lexicographic search: the first equal-cost solution wins.
        if self.best.as_ref().is_some_and(|best| best.0 <= lower) {
            return Ok(());
        }
        if i == self.rows.len() {
            self.best = Some(Choice(lower, chosen.clone(), cols));
            return Ok(());
        }
        for (f, u) in FACTORS.into_iter().enumerate() {
            let next: Vec<_> = masks
                .iter()
                .zip(&self.rows[i])
                .map(|(m, row)| m & row[f])
                .collect();
            if !next.contains(&0) {
                chosen.push(u);
                self.visit(chosen, &next)?;
                chosen.pop();
            }
        }
        Ok(())
    }
}

impl Grid {
    fn minimum(&self, z: usize) -> Result<Option<ParentGrid>, Failure> {
        let [a, b] = self.shape;
        if self.cells.iter().all(|p| p.fits([1, 1, z], LIMIT)) {
            return Ok(Some(ParentGrid {
                u: vec![1; a],
                v: vec![1; b],
            }));
        }
        let swap = a > b;
        let (n, m) = (a.min(b), a.max(b));
        let mut rows = vec![vec![[0; FACTORS.len()]; m]; n];
        for (i, row) in rows.iter_mut().enumerate() {
            for (j, masks) in row.iter_mut().enumerate() {
                let cell = &self.cells[if swap { j * b + i } else { i * b + j }];
                for (r, u) in FACTORS.into_iter().enumerate() {
                    for (s, v) in FACTORS.into_iter().enumerate() {
                        let counts = if swap { [v, u, z] } else { [u, v, z] };
                        if cell.fits(counts, LIMIT) {
                            masks[r] |= 1 << s;
                        }
                    }
                }
                if masks.iter().all(|&x| x == 0) {
                    return Ok(None);
                }
            }
        }
        let mut search = Search {
            rows,
            best: None,
            fuel: spline::MAX_CONTROLS,
        };
        search.visit(&mut Vec::new(), &vec![ALL; m])?;
        Ok(search.best.map(|Choice(_, u, v)| {
            if swap {
                ParentGrid { u: v, v: u }
            } else {
                ParentGrid { u, v }
            }
        }))
    }
}

pub(super) fn minimize(
    grids: &[Grid],
    initial: usize,
) -> Result<(usize, usize, Vec<ParentGrid>), Failure> {
    let mut best: Option<(usize, usize, Vec<ParentGrid>)> = None;
    'height: for z in FACTORS {
        if best.as_ref().is_some_and(|b| b.0 <= z * initial) {
            break;
        }
        let mut cost = 0;
        let mut choices = Vec::new();
        for grid in grids {
            let Some(plan) = grid.minimum(z)? else {
                continue 'height;
            };
            cost += plan.spans(z);
            choices.push(plan);
        }
        if best.as_ref().is_none_or(|b| cost < b.0) {
            best = Some((cost, z, choices));
        }
    }
    best.ok_or(Failure::NoDyadicGrid)
}
