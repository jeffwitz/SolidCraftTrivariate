//! One quadrangulation of a cyclic correspondence, not one mesh per plane.
//! All feasibility predicates include motion between consecutive stations.
mod perforated;
mod round;
use super::*;
use crate::{
    curved_skeleton,
    exact::{
        moving,
        planar::{lerp, signed_area},
    },
};

type Quad = [usize; 4];

#[derive(Clone)]
struct Ring {
    points: Vec<Point>,
    // One label per boundary interval; interior vertices come last.
    labels: Vec<String>,
}

enum Outline {
    Linear(Ring),
    Circle(Profile),
}

impl Outline {
    fn parse(level: &Level) -> Result<Self> {
        let sketch = curved_skeleton::separated_section(&level.section)?;
        if !sketch.operations.is_empty() {
            return Err("polygon loft requires one solid contour".into());
        }
        Self::contour(&sketch.outer, level.section.field("outer")?, level.shift)
    }

    fn contour(contour: &curved_skeleton::Loop, recipe: &Json, shift: usize) -> Result<Self> {
        if contour.spans.iter().any(|s| !s.exact_line) {
            let profile = Profile::parse(contour)?;
            if !profile.round || shift != 0 {
                return Err("expected one unshifted full circle".into());
            }
            return Ok(Self::Circle(profile));
        }
        let spans = &contour.spans;
        // Gauge normalization can change the seam. Recover the authored one.
        let first = recipe
            .field("entity_ids")?
            .items()?
            .first()
            .ok_or("missing polygon seam")?
            .text()?;
        let seam = spans
            .iter()
            .position(|s| s.entity_id == first)
            .ok_or("unknown polygon seam")?;
        let mut points = Vec::new();
        let mut labels = Vec::new();
        for s in spans.iter().cycle().skip(seam).take(spans.len()) {
            let h = &s.controls[0];
            points.push(from_fn(|i| &h[i] / &h[2]));
            labels.push(s.entity_id.clone());
        }
        if signed_area(&points).is_negative() {
            points[1..].reverse();
            labels.reverse();
        }
        if shift >= points.len() {
            return Err("invalid polygon correspondence".into());
        }
        points.rotate_left(shift);
        labels.rotate_left(shift);
        Ok(Self::Linear(Ring { points, labels }))
    }
}

impl Ring {
    fn split(&mut self, i: usize) {
        let j = (i + 1) % self.labels.len();
        let p = lerp(&self.points[i], &self.points[j], &(Q::one() / n(2)));
        self.points.insert(i + 1, p);
        self.labels.insert(i + 1, self.labels[i].clone());
    }

    fn triple(&self, indices: [usize; 3]) -> [&Point; 3] {
        indices.map(|i| &self.points[i])
    }
}

const BISECTIONS: usize = 12;

// A first change of a simple polygon requires a vertex on a nonincident
// edge (also catches edge collapse and backtracking at adjacent sides).
fn simple(rows: &[Ring]) -> Result<()> {
    let count = rows[0].labels.len();
    if rows.iter().any(|r| r.labels.len() != count) {
        return Err("loft corner count changed".into());
    }
    if rows.len() * count > spline::MAX_EXTRACTED_CELLS {
        return Err("loft correspondence budget".into());
    }
    for i in 0..count {
        let j = (i + 1) % count;
        for k in (0..count).filter(|&k| k != i && k != j) {
            let t = [i, j, k];
            if !rows
                .windows(2)
                .all(|r| moving::clear(r[0].triple(t), r[1].triple(t), BISECTIONS))
            {
                return Err("moving loft boundary contact not excluded".into());
            }
        }
    }
    Ok(())
}

fn convex(rows: &[Ring], q: Quad) -> bool {
    (0..4).all(|i| {
        let t = from_fn(|j| q[(i + j) % 4]);
        rows.windows(2)
            .all(|r| moving::left(r[0].triple(t), r[1].triple(t)))
    })
}

// The quad adjacent to the closing chord leaves three smaller chains of
// odd edge count. A single witness per interval suffices: outside that
// interval only the two endpoints of its closing chord are visible.
fn dissect(rows: &[Ring], budget: &mut usize) -> Option<Vec<Quad>> {
    let count = rows[0].labels.len();
    let mut witness = vec![vec![None; count]; count];
    for span in (3..count).step_by(2) {
        for i in 0..count - span {
            let j = i + span;
            'search: for a in (i + 1..j - 1).step_by(2) {
                for b in (a + 1..j).step_by(2) {
                    let q = [i, a, b, j];
                    if q.windows(2)
                        .any(|s| s[1] > s[0] + 1 && witness[s[0]][s[1]].is_none())
                    {
                        continue;
                    }
                    *budget = budget.checked_sub(rows.len() - 1)?;
                    if convex(rows, q) {
                        witness[i][j] = Some(q);
                        break 'search;
                    }
                }
            }
        }
    }
    let mut out = vec![];
    let mut stack = vec![(0, count - 1)];
    while let Some((i, j)) = stack.pop() {
        if j == i + 1 {
            continue;
        }
        let q = witness[i][j]?;
        out.push(q);
        stack.extend(q.windows(2).map(|p| (p[0], p[1])));
    }
    Some(out)
}

fn plan(mut rows: Vec<Ring>) -> Result<(Vec<Ring>, Vec<Quad>)> {
    simple(&rows)?;
    let count = rows[0].labels.len();
    let mut budget = spline::MAX_CONTROLS;
    if count % 2 == 0 {
        if let Some(q) = dissect(&rows, &mut budget) {
            return Ok((rows, q));
        }
    } else {
        for i in 0..count {
            let mut split = rows.clone();
            for row in &mut split {
                row.split(i)
            }
            if let Some(q) = dissect(&split, &mut budget) {
                return Ok((split, q));
            }
            if budget == 0 {
                break;
            }
        }
    }
    // A vertex star also admits odd contours without a feasible chord,
    // including triangles. Prove every quad; never collapse a side.
    for r in &mut rows {
        let centre = from_fn(|d| r.points.iter().map(|p| &p[d]).sum::<Q>() / n(count as i64));
        for i in (0..count).rev() {
            r.split(i)
        }
        r.points.push(centre);
    }
    let end = 2 * count;
    let quads: Vec<_> = (0..end)
        .step_by(2)
        .map(|i| [i, i + 1, end, (i + end - 1) % end])
        .collect();
    if quads.iter().all(|q| convex(&rows, *q)) {
        Ok((rows, quads))
    } else {
        Err("indeterminate: no common regular polygon partition".into())
    }
}

fn chart(rows: &[Ring], q: Quad) -> Chart {
    let planes = rows
        .iter()
        .map(|r| {
            [0, 3, 1, 2]
                .map(|i| {
                    let [x, y] = r.points[q[i]].clone();
                    [x, y, Q::one()]
                })
                .into()
        })
        .collect();
    let count = rows[0].labels.len();
    let mut edges = vec![];
    for (k, (axis, upper)) in [(1, false), (0, true), (1, true), (0, false)]
        .into_iter()
        .enumerate()
    {
        let i = q[k];
        if i < count && !rows[0].labels[i].is_empty() && q[(k + 1) % 4] == (i + 1) % count {
            edges.push((
                axis,
                upper,
                rows.iter().map(|r| r.labels[i].clone()).collect(),
            ));
        }
    }
    Chart { planes, edges }
}

pub(super) fn charts(levels: &[Level]) -> Result<Vec<Chart>> {
    if !levels[0].section.field("operations")?.items()?.is_empty() {
        return perforated::charts(levels);
    }
    let outlines = levels
        .iter()
        .map(Outline::parse)
        .collect::<Result<Vec<_>>>()?;
    if outlines.iter().any(|r| matches!(r, Outline::Circle(_))) {
        return round::charts(outlines);
    }
    let (rows, quads) = plan(
        outlines
            .into_iter()
            .filter_map(|r| match r {
                Outline::Linear(r) => Some(r),
                Outline::Circle(_) => None,
            })
            .collect(),
    )?;
    Ok(quads.into_iter().map(|q| chart(&rows, q)).collect())
}
