//! Exact composition of a homogeneous tensor spline with a trilinear chart.
use super::{
    bezier::{tensor_value, Q},
    spline,
    spline_tensor::{coordinates, index, interpolate_pieces},
};
use num_traits::{One, Zero};
use std::array::from_fn;
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, &'static str>;
type Point = [Q; 3];
type Map = [Point; 8];

pub(crate) struct Source {
    pub degrees: [usize; 3],
    pub knots: [Vec<Q>; 3],
    pub controls: Vec<[Q; 4]>,
}

pub(crate) struct Image {
    pub degrees: [usize; 3],
    pub knots: [Vec<Q>; 3],
    pub shape: [usize; 3],
    pub controls: Vec<[Q; 4]>,
}

impl Source {
    // All endpoints belong to the same homogeneous net, including at a
    // knot. Independently normalizing extracted spans would break this.
    fn homogeneous(&self, p: &Point) -> Result<[Q; 4]> {
        let mut b = Vec::new();
        let shape = from_fn(|i| self.knots[i].len() - self.degrees[i] - 1);
        for i in 0..3 {
            let (values, _) = spline::basis(self.degrees[i], &self.knots[i], &p[i])
                .map_err(|_| "invalid source station")?;
            b.push(
                values
                    .into_iter()
                    .enumerate()
                    .filter(|(_, v)| !v.is_zero())
                    .collect::<Vec<_>>(),
            );
        }
        let mut out = from_fn(|_| Q::zero());
        for pos in coordinates(from_fn(|i| b[i].len())) {
            let at = from_fn(|i| b[i][pos[i]].0);
            let weight: Q = (0..3).map(|i| &b[i][pos[i]].1).product();
            let c = &self.controls[index(shape, at)];
            for k in 0..4 {
                out[k] += &weight * &c[k];
            }
        }
        Ok(out)
    }

    /// The caller validates the source and the chart. Each source coordinate
    /// contributes its degree exactly once to every chart axis it depends on.
    pub(crate) fn compose(&self, map: &Map) -> Result<Image> {
        let mut degrees = [0usize; 3];
        let mut lines: [BTreeSet<Q>; 3] = from_fn(|_| BTreeSet::from([Q::zero(), Q::one()]));
        for a in 0..3 {
            let uses: Vec<_> = (0..3)
                .filter(|&j| (0..8).any(|i| map[i][a] != map[i ^ (4 >> j)][a]))
                .collect();
            for &j in &uses {
                degrees[j] += self.degrees[a];
            }
            let ks = &self.knots[a];
            for v in map {
                if v[a] < ks[self.degrees[a]] || v[a] > ks[ks.len() - self.degrees[a] - 1] {
                    return Err("chart leaves the source domain");
                }
            }
            for (k, _) in spline::interior_knots(self.degrees[a], ks) {
                if map.iter().any(|v| v[a] < k) && map.iter().any(|v| v[a] > k) {
                    let &[j] = uses.as_slice() else {
                        return Err("source knot crosses a nonseparable chart");
                    };
                    let t = (&k - &map[0][a]) / (&map[4 >> j][a] - &map[0][a]);
                    lines[j].insert(t);
                }
            }
        }
        let breaks = lines.map(|b| Vec::from_iter(b));
        let (shape, controls) = interpolate_pieces(degrees, &breaks, |x| {
            self.homogeneous(&tensor_value([1; 3], map, &x))
        })?;
        let knots = from_fn(|j| {
            let mut k = vec![Q::zero()];
            for t in &breaks[j] {
                k.extend(vec![t.clone(); degrees[j]]);
            }
            k.push(Q::one());
            k
        });
        Ok(Image {
            degrees,
            knots,
            shape,
            controls,
        })
    }
}
