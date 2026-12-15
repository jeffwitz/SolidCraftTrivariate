//! Fused rational evaluation and Q4 volume moments for physical THB.
//! Private buffers of the Python driver, consumed within a single solve.
//! The caller computes the Gauss rule and Lagrange factors for each axis.
use std::io::{self, Read, Write};

#[path = "thb_action.rs"]
pub mod action;
#[path = "thb_stencil.rs"]
pub mod stencil;

type Result<T> = std::result::Result<T, &'static str>;
type Point = [f64; 4];
type Moments = [f64; 125];
type V = [f64; 3];

struct Input<'a>(&'a [u8]);

impl Input<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let (head, rest) = self.0.split_at_checked(N).ok_or("short THB buffer")?;
        self.0 = rest;
        Ok(head.try_into().unwrap())
    }

    fn index(&mut self) -> Result<usize> {
        Ok(u32::from_le_bytes(self.take()?) as usize)
    }

    fn real(&mut self) -> Result<f64> {
        let x = f64::from_le_bytes(self.take()?);
        x.is_finite().then_some(x).ok_or("nonfinite THB input")
    }

    fn vector(&mut self) -> Result<V> {
        Ok([self.real()?, self.real()?, self.real()?])
    }
}

struct Factor {
    value: [f64; 5],
    slope: [f64; 5],
    weight: f64,
}

struct Chart {
    origin: V,
    net: Vec<Point>,
    size: [usize; 3],
    rules: [Vec<Factor>; 3],
}

impl Chart {
    fn read(b: &mut Input) -> Result<Self> {
        let origin = b.vector()?;
        let size = [b.index()?, b.index()?, b.index()?];
        if !size.iter().all(|d| (2..=5).contains(d)) {
            return Err("unsupported THB geometry degree");
        }
        let mut net = Vec::new();
        for _ in 0..size.iter().product::<usize>() {
            let [x, y, z] = b.vector()?;
            net.push([x, y, z, b.real()?]);
        }
        let mut rules = [vec![], vec![], vec![]];
        for (rule, d) in rules.iter_mut().zip(size) {
            let len = b.index()?;
            if len == 0 {
                return Err("empty THB rule");
            }
            for _ in 0..len {
                let mut f = Factor {
                    value: [0.; 5],
                    slope: [0.; 5],
                    weight: b.real()?,
                };
                if f.weight <= 0. {
                    return Err("invalid Gauss weight");
                }
                for v in f.value[..d].iter_mut().chain(&mut f.slope[..d]) {
                    *v = b.real()?;
                }
                rule.push(f);
            }
        }
        Ok(Self {
            origin,
            net,
            size,
            rules,
        })
    }

    fn count(&self) -> Result<usize> {
        self.rules
            .iter()
            .try_fold(1usize, |n, rule| n.checked_mul(rule.len()))
            .ok_or("THB sample count overflow")
    }
}

// Transverse lookup entries represent entire columns. For a spatial
// hierarchy each entry maps to a single leaf and stride is zero.
struct Leaf {
    scale: V,
    first: usize,
    stride: usize,
}

struct Grid {
    n: V,
    shape: [usize; 3],
    axes: [V; 3],
    origin: V,
    h: V,
    margin: f64,
    lookup: Vec<u32>,
    rows: Vec<Leaf>,
    count: usize,
}

impl Grid {
    fn read(b: &mut Input) -> Result<Self> {
        let n = b.vector()?;
        let origin = b.vector()?;
        let h = b.vector()?;
        let axes = [b.vector()?, b.vector()?, b.vector()?];
        let margin = b.real()?;
        let count = b.index()?;
        let shape = [b.index()?, b.index()?, b.index()?];
        let len = shape.iter().try_fold(1usize, |i, j| i.checked_mul(*j));
        if !matches!(len, Some(1..=24_000_000))
            || !(1..=80_000).contains(&count)
            || n.iter().chain(&h).any(|x| *x <= 0.)
            || margin < 0.
        {
            return Err("invalid THB grid or budget");
        }
        let mut rows = vec![];
        for _ in 0..b.index()? {
            let scale = [b.index()? as f64, b.index()? as f64, b.index()? as f64];
            let first = b.index()?;
            let stride = b.index()?;
            if scale.contains(&0.) || first >= count || stride > count {
                return Err("invalid THB leaf");
            }
            rows.push(Leaf {
                scale,
                first,
                stride,
            });
        }
        let lookup = (0..len.unwrap())
            .map(|_| b.take().map(u32::from_le_bytes))
            .collect::<Result<Vec<_>>>()?;
        if lookup.iter().any(|&v| v as usize >= rows.len()) {
            return Err("unknown THB leaf");
        }
        Ok(Self {
            n,
            origin,
            h,
            axes,
            margin,
            count,
            shape,
            lookup,
            rows,
        })
    }

    #[inline]
    fn locate(&self, x: V) -> Result<(usize, V)> {
        let r: V = std::array::from_fn(|i| x[i] - self.origin[i]);
        let mut u = [0.; 3];
        let mut id = 0;
        for i in 0..3 {
            let a = self.axes[i];
            u[i] = (r[0] * a[0] + r[1] * a[1] + r[2] * a[2]) / self.h[i];
            if !(u[i] >= -self.margin && u[i] <= self.n[i] + self.margin) {
                return Err("outside background grid");
            }
            let side = self.shape[i];
            let k = (u[i] * (side as f64 / self.n[i])) as usize;
            id = id * side + k.min(side - 1);
        }
        let leaf = &self.rows[self.lookup[id] as usize];
        let row = leaf.first + leaf.stride * ((u[0] as usize).min(self.n[0] as usize - 1));
        for (i, t) in u.iter_mut().enumerate() {
            *t *= leaf.scale[i];
            *t -= (*t as usize).min((self.n[i] * leaf.scale[i]) as usize - 1) as f64;
        }
        Ok((row, u))
    }
}

#[inline]
fn add(out: &mut Point, a: Point, w: f64) {
    for k in 0..4 {
        out[k] += a[k] * w;
    }
}

#[inline]
fn powers(t: f64) -> [f64; 5] {
    let t2 = t * t;
    [1., t, t2, t * t2, t2 * t2]
}

#[inline]
fn accumulate(m: &mut Moments, [x, y, z]: V, w: f64) {
    let yz = powers(y);
    let z = powers(z);
    for (slice, a) in m.chunks_exact_mut(25).zip(powers(x)) {
        for (row, b) in slice.chunks_exact_mut(5).zip(yz) {
            for (entry, c) in row.iter_mut().zip(z) {
                *entry += ((a * w) * b) * c;
            }
        }
    }
}

#[inline]
fn sample(
    g: &Grid,
    moments: &mut [Moments],
    origin: V,
    p: Point,
    d: [Point; 3],
    weight: f64,
) -> Result<()> {
    if !(p[3] > 0. && p[3].is_finite()) {
        return Err("invalid homogeneous denominator");
    }
    let y: V = std::array::from_fn(|k| p[k] / p[3]);
    let [a, b, c]: [V; 3] = d.map(|r| std::array::from_fn(|k| (r[k] - y[k] * r[3]) / p[3]));
    let det = a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    if !(det > 0. && det.is_finite()) {
        return Err("nonpositive native measure");
    }
    let (row, t) = g.locate(std::array::from_fn(|k| y[k] + origin[k]))?;
    accumulate(
        moments.get_mut(row).ok_or("invalid THB row")?,
        t,
        weight * det,
    );
    Ok(())
}

// Contract the first two axes once per tensor line. Keep only the
// homogeneous position and its three derivatives live at the last node.
fn chart(g: &Grid, c: &Chart, moments: &mut [Moments]) -> Result<()> {
    let [nu, nv, nw] = c.size;
    for u in &c.rules[0] {
        let mut first = [[[0.; 4]; 2]; 25];
        for i in 0..nu {
            for (j, pair) in first.iter_mut().take(nv * nw).enumerate() {
                let point = c.net[i * nv * nw + j];
                add(&mut pair[0], point, u.value[i]);
                add(&mut pair[1], point, u.slope[i]);
            }
        }
        for v in &c.rules[1] {
            let mut line = [[[0.; 4]; 3]; 5];
            for j in 0..nv {
                for (k, item) in line.iter_mut().take(nw).enumerate() {
                    let [p, pu] = first[j * nw + k];
                    add(&mut item[0], p, v.value[j]);
                    add(&mut item[1], pu, v.value[j]);
                    add(&mut item[2], p, v.slope[j]);
                }
            }
            for w in &c.rules[2] {
                let mut p = [0.; 4];
                let mut d = [[0.; 4]; 3];
                for (k, item) in line.iter().take(nw).enumerate() {
                    add(&mut p, item[0], w.value[k]);
                    add(&mut d[0], item[1], w.value[k]);
                    add(&mut d[1], item[2], w.value[k]);
                    add(&mut d[2], item[0], w.slope[k]);
                }
                sample(g, moments, c.origin, p, d, u.weight * v.weight * w.weight)?;
            }
        }
    }
    Ok(())
}

pub fn run() -> Result<()> {
    let mut bytes = vec![];
    io::stdin()
        .read_to_end(&mut bytes)
        .map_err(|_| "read THB buffers")?;
    let b = &mut Input(&bytes);
    let grid = Grid::read(b)?;
    let mut charts = vec![];
    while !b.0.is_empty() {
        let c = Chart::read(b)?;
        charts.push((c.count()?, c));
    }
    if charts.is_empty() {
        return Err("missing THB chart");
    }
    drop(bytes);

    // Fixed groups and reduction order, independent of OS thread scheduling.
    charts.sort_by_key(|(n, _)| std::cmp::Reverse(*n));
    let samples = charts
        .iter()
        .try_fold(0usize, |t, (n, _)| t.checked_add(*n))
        .ok_or("THB sample count overflow")?;
    let groups = (samples / 1_000_000).clamp(1, 4).min(charts.len());
    let mut jobs = vec![vec![]; groups];
    let mut costs = vec![0; groups];
    for (n, c) in &charts {
        let k = (0..groups).min_by_key(|&i| costs[i]).unwrap();
        jobs[k].push(c);
        costs[k] += n;
    }
    let mut m = std::thread::scope(|s| -> Result<_> {
        let threads = jobs
            .into_iter()
            .map(|job| {
                let g = &grid;
                s.spawn(move || {
                    let mut out = vec![[0.; 125]; g.count];
                    for c in job {
                        chart(g, c, &mut out)?;
                    }
                    Ok(out)
                })
            })
            .collect::<Vec<_>>();
        let mut merged: Option<Vec<Moments>> = None;
        for thread in threads {
            let part = thread.join().map_err(|_| "THB worker panic")??;
            if let Some(total) = &mut merged {
                for (a, b) in total.iter_mut().zip(part) {
                    for (x, y) in a.iter_mut().zip(b) {
                        *x += y;
                    }
                }
            } else {
                merged = Some(part);
            }
        }
        Ok(merged.unwrap())
    })?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    for x in m.iter_mut().flatten() {
        if !x.is_finite() {
            return Err("nonfinite THB moments");
        }
        out.write_all(&x.to_le_bytes())
            .map_err(|_| "write THB moments")?;
    }
    out.flush().map_err(|_| "flush THB moments")
}
