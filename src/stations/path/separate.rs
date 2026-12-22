//! Oriented boxes in the original material frame, then exact projection of
//! the homogeneous control hull. No distance tolerance, even on contact.
use super::*;
struct Hull {
    points: Vec<Point3>,
    bounds: [[Q; 2]; 3],
}
impl Hull {
    fn new(f: &Frame, rect: &[[Q; 2]; 2], columns: &[Station]) -> Self {
        let mut points = vec![];
        for m in columns {
            for x in &rect[0] {
                for y in &rect[1] {
                    let p: Point3 = from_fn(|i| (&m[i] * x + &m[4 + i] * y + &m[8 + i]) / &m[11]);
                    points.push(p);
                }
            }
        }
        let bounds = from_fn(|k| range(&points, &f.axes[k]));
        Self { points, bounds }
    }
    fn clear(&self, other: &Self) -> bool {
        let gap = |a: &[Q; 2], b: &[Q; 2]| a[1] < b[0] || b[1] < a[0];
        if self
            .bounds
            .iter()
            .zip(&other.bounds)
            .any(|(a, b)| gap(a, b))
        {
            return true;
        }
        let centre = |h: &Hull| -> Point3 {
            from_fn(|i| {
                h.points.iter().map(|p| &p[i]).sum::<Q>() / Q::from_integer(h.points.len().into())
            })
        };
        let d = difference(&centre(self), &centre(other));
        gap(&range(&self.points, &d), &range(&other.points, &d))
    }
}
fn range(points: &[Point3], d: &Point3) -> [Q; 2] {
    let mut it = points.iter().map(|p| dot3_q(p, d));
    let a = it.next().unwrap();
    it.fold([a.clone(), a], |[l, h], v| [l.min(v.clone()), h.max(v)])
}
struct Proof<'a> {
    f: &'a Frame,
    rect: [[Q; 2]; 2],
    fuel: usize,
}
impl Proof<'_> {
    fn split(&mut self, a: &[Station], b: &[Station], other: &Hull, depth: usize) -> bool {
        if depth == 0 || self.fuel == 0 {
            return false;
        }
        self.fuel -= 1;
        let (x, y) = bezier::split(a, &(Q::one() / n(2)));
        [x, y].into_iter().all(|half| {
            let h = Hull::new(self.f, &self.rect, &half);
            h.clear(other) || self.split(b, &half, &h, depth - 1)
        })
    }
}
pub(super) fn prove(
    section: &RegularSection,
    f: &Frame,
    parts: &[Segment],
    closed: bool,
) -> Result<()> {
    let mut proof = Proof {
        f,
        rect: from_fn(|d| rigid::support(section, d)),
        fuel: spline::MAX_EXTRACTED_CELLS,
    };
    let hulls = parts
        .iter()
        .map(|s| Hull::new(f, &proof.rect, &s.columns))
        .collect::<Vec<_>>();
    for i in 0..parts.len() {
        for j in i + 2..parts.len() {
            if closed && i == 0 && j + 1 == parts.len() {
                continue;
            }
            if !hulls[i].clear(&hulls[j])
                && !proof.split(&parts[i].columns, &parts[j].columns, &hulls[j], 12)
            {
                return Err(format!(
                    "indeterminate: separation of segments {i} and {j} not proved"
                ));
            }
        }
    }
    Ok(())
}
