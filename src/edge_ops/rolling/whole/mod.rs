//! Rolling fillets clipped to the original station surfaces.
use super::super::trihedral;
use super::{Frame, Ratio, WideNurbsBody, WideNurbsVolume, Q};
use crate::exact::{
    outward::B,
    polynomial::bernstein_to_power,
    spline_tensor::{coordinates, index, map_axis},
};
use num_traits::Zero;
use std::array::from_fn;
mod neighbors;
mod solid;
mod system;
pub use solid::{construct, RoundedStock};
mod verify;
const N: usize = 10;
const GRID: f64 = (1_u64 << 36) as f64;
type X<T> = [T; N];
type P<T> = [T; 3];
type Net = [X<f64>; 16];
type Result<T> = std::result::Result<T, &'static str>;

#[derive(Clone, Copy)]
struct Map<T> {
    metric: P<T>,
    line: [P<T>; 3],
    hess: [[P<T>; 3]; 3],
}
impl<T: Copy> Map<T> {
    fn cast<R>(&self, f: impl Fn(T) -> R + Copy) -> Map<R> {
        Map {
            metric: self.metric.map(f),
            line: self.line.map(|x| x.map(f)),
            hess: self.hess.map(|x| x.map(|y| y.map(f))),
        }
    }
}
struct Stock {
    origin: P<Q>,
    line: [P<Q>; 3],
    hess: [[P<Q>; 3]; 3],
    model: Map<B>,
}
impl Stock {
    fn read(v: &WideNurbsVolume, k: usize, end: [bool; 2], radius: Q) -> Result<Self> {
        if k >= 3
            || v.shape != v.degrees.map(|x| x + 1)
            || v.controls.iter().any(|c| c[3] != v.controls[0][3])
        {
            return Err("whole fillet needs one polynomial source span");
        }
        let frame = Frame::new(v, radius)?;
        let shape = from_fn(|i| v.shape[(k + i) % 3]);
        let mut data: Vec<[Q; 6]> = coordinates(shape)
            .map(|p| {
                let mut at = [0; 3];
                for i in 0..3 {
                    at[(k + i) % 3] = if i > 0 && end[i - 1] {
                        shape[i] - 1 - p[i]
                    } else {
                        p[i]
                    }
                }
                let h = v.controls[index(v.shape, at)];
                let f = frame.local(h);
                from_fn(|j| {
                    if j < 3 {
                        &f[j] / &f[3]
                    } else {
                        Q::new(h[j - 3].into(), h[3].into())
                    }
                })
            })
            .collect();
        for a in 0..3 {
            (_, data) = map_axis(shape, &data, a, |row| {
                let mut out = vec![from_fn(|_| Q::zero()); row.len()];
                for j in 0..6 {
                    let line = row.iter().map(|x| x[j].clone()).collect::<Vec<_>>();
                    for (i, c) in bernstein_to_power(&line).into_iter().enumerate() {
                        out[i][j] = c
                    }
                }
                Ok(out)
            })
            .map_err(|_| "invalid polynomial source net")?;
        }
        for p in coordinates(shape) {
            if p.iter().sum::<usize>() > 2 && data[index(shape, p)].iter().any(|x| !x.is_zero()) {
                return Err("whole fillet needs total polynomial degree at most two");
            }
        }
        let term = |i: usize, j: Option<usize>, offset: usize| {
            let mut at = [0; 3];
            at[i] += 1;
            if let Some(b) = j {
                at[b] += 1
            }
            from_fn(|h| {
                if at[i] >= shape[i] {
                    Q::zero()
                } else {
                    let x = &data[index(shape, at)][h + offset];
                    if j == Some(i) {
                        x + x
                    } else {
                        x.clone()
                    }
                }
            })
        };
        let model = Map {
            metric: frame.metric.each_ref().map(B::rational),
            line: from_fn(|i| term(i, None, 0).each_ref().map(B::rational)),
            hess: from_fn(|i| from_fn(|j| term(i, Some(j), 0).each_ref().map(B::rational))),
        };
        Ok(Self {
            origin: from_fn(|i| data[0][i + 3].clone()),
            line: from_fn(|i| term(i, None, 3)),
            hess: from_fn(|i| from_fn(|j| term(i, Some(j), 3))),
            model,
        })
    }
}
pub struct Path {
    pub max_deviation_mm: Q,
    pub spans: [usize; 2],
    nets: Vec<Net>,
}
impl Path {
    /// Bicubic control pairs in inward source coordinates. Station varies
    /// slowest in both the span table and the row-major control table.
    pub fn patches(&self) -> impl Iterator<Item = [[f64; 2]; 16]> + '_ {
        self.nets.iter().map(|net| net.map(|x| [x[8], x[9]]))
    }
}
/// Fit a full rolling strip in source coordinates. Spans are the number
/// along the edge and across the full arc. The latter must be even.
pub fn fit(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    radius: Ratio,
    spans: [usize; 2],
) -> Result<Path> {
    Ok(prepare(body, parent, k, upper, radius, spans)?.0)
}
fn prepare(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    radius: Ratio,
    spans: [usize; 2],
) -> Result<(Path, Stock)> {
    let [nu, nz] = spans;
    if radius.numerator() <= 0
        || nu == 0
        || nz == 0
        || nz % 2 != 0
        || nu.saturating_mul(nz) > crate::exact::spline::MAX_EXTRACTED_CELLS
    {
        return Err("invalid whole fillet radius or grid budget");
    }
    let source = trihedral::certified_parent(body, parent)?;
    let r = crate::nurbs_volume::rational(radius);
    let stock = Stock::read(source, k, upper, r.clone())?;
    let nets = stock.model.cast(B::mid).fit(nu, nz)?;
    let max_deviation_mm = verify::check(&stock.model, &nets, spans, &r, k)?;
    Ok((
        Path {
            max_deviation_mm,
            spans,
            nets,
        },
        stock,
    ))
}
