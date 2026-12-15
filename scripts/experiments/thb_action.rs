//! Q2 physical elasticity action. One independent invocation per leaf, followed
//! by one gather per node. No stiffness blocks or concurrent floating writes.
use super::{Input, Moments, Result, V};
use std::io::{self, Read, Write};

type Local = [V; 27];
type Stress = [f64; 6];
const COMPONENT: [[usize; 3]; 3] = [[0, 3, 4], [3, 1, 5], [4, 5, 2]];
const STRIDE: [usize; 3] = [9, 3, 1];

// Tensor product cardinal coefficients -> monomials or the transpose.
fn basis(a: &mut Local, transpose: bool) {
    for s in STRIDE {
        for i in 0..27 {
            if i / s % 3 != 0 {
                continue;
            }
            for d in 0..3 {
                let (x, y, z) = (a[i][d], a[i + s][d], a[i + 2 * s][d]);
                let v = if transpose {
                    [0.5 * (x + z) - y, 0.5 * x + y - z, 0.5 * z]
                } else {
                    [0.5 * (x + y), y - x, 0.5 * (x + z) - y]
                };
                for k in 0..3 {
                    a[i + k * s][d] = v[k];
                }
            }
        }
    }
}

fn stress(u: &Local, inv: V, lambda: f64, mu: f64) -> [Stress; 27] {
    std::array::from_fn(|i| {
        let mut out = [0.; 6];
        let mut div = 0.;
        for (d, s) in STRIDE.into_iter().enumerate() {
            let k = i / s % 3;
            if k == 2 {
                continue;
            }
            let diff = (k + 1) as f64 * inv[d];
            div += diff * u[i + s][d];
            for j in 0..3 {
                out[COMPONENT[d][j]] += mu * diff * u[i + s][j];
            }
        }
        for val in &mut out[..3] {
            *val = 2. * *val + lambda * div;
        }
        out
    })
}

// Exponent a in base three, with the same digits in base five.
// Each of the six work-conjugate components uses the same M[a+b].
pub(super) const fn offset(i: usize) -> usize {
    25 * (i / 9) + 5 * ((i / 3) % 3) + i % 3
}

fn action(mut u: Local, m: &Moments, inv: V, lambda: f64, mu: f64) -> Local {
    basis(&mut u, false);
    let sigma = stress(&u, inv, lambda, mu);
    let mut out = [[0.; 3]; 27];
    for a in 0..26 {
        let mut t = [0.; 6];
        for b in 0..26 {
            let w = m[offset(a) + offset(b)];
            for (v, s) in t.iter_mut().zip(sigma[b]) {
                *v += w * s;
            }
        }
        for (d, s) in STRIDE.into_iter().enumerate() {
            let k = a / s % 3;
            if k == 2 {
                continue;
            }
            let diff = (k + 1) as f64 * inv[d];
            for j in 0..3 {
                out[a + s][j] += t[COMPONENT[d][j]] * diff;
            }
        }
    }
    basis(&mut out, true);
    out
}

struct Operator {
    inv: Vec<V>,
    moments: Vec<Moments>,
    nodes: Vec<[u32; 27]>,
    ptr: Vec<u32>,
    incident: Vec<u32>,
    lambda: f64,
    mu: f64,
    threads: usize,
}

impl Operator {
    fn read(b: &mut Input) -> Result<Self> {
        let threads = b
            .index()?
            .min(std::thread::available_parallelism().map_or(1, usize::from));
        let n = b.index()?;
        let cells = b.index()?;
        let young = b.real()?;
        let nu = b.real()?;
        if threads == 0
            || !(1..=80000).contains(&cells)
            || !(1..=27 * cells).contains(&n)
            || young <= 0.
            || nu <= -1.
            || nu >= 0.5
        {
            return Err("invalid THB action dimensions or material");
        }
        let mu = young / (2. * (1. + nu));
        let lambda = 2. * mu * nu / (1. - 2. * nu);
        let mut inv = Vec::new();
        for _ in 0..cells {
            let v = b.vector()?;
            if v.iter().any(|&x| x <= 0.) {
                return Err("invalid THB spacing");
            }
            inv.push(v);
        }
        let mut ptr = vec![0u32; n + 1];
        let mut nodes = Vec::new();
        for _ in 0..cells {
            let mut ids = [0; 27];
            for i in &mut ids {
                let j = b.index()?;
                if j >= n {
                    return Err("invalid THB action node");
                }
                ptr[j + 1] += 1;
                *i = j as u32;
            }
            nodes.push(ids);
        }
        for j in 0..n {
            ptr[j + 1] += ptr[j];
        }
        let mut incident = vec![0; 27 * cells];
        let mut next = ptr.clone();
        for (i, &j) in nodes.iter().flatten().enumerate() {
            let p = &mut next[j as usize];
            incident[*p as usize] = i as u32;
            *p += 1;
        }
        let mut moments = vec![[0.; 125]; cells];
        for m in &mut moments {
            for x in &mut *m {
                *x = b.real()?;
            }
            if m[0] <= 0. {
                return Err("invalid active volume");
            }
        }
        if !b.0.is_empty() {
            return Err("trailing THB action data");
        }
        Ok(Self {
            inv,
            moments,
            nodes,
            ptr,
            incident,
            lambda,
            mu,
            threads,
        })
    }

    fn apply(&self, x: &[V], workspace: &mut [Local]) -> Vec<V> {
        let batch = self.nodes.len().div_ceil(self.threads).max(64);
        std::thread::scope(|s| {
            for (chunk, rows) in workspace.chunks_mut(batch).enumerate() {
                s.spawn(move || {
                    for (i, out) in rows.iter_mut().enumerate() {
                        let j = chunk * batch + i;
                        let values = self.nodes[j].map(|id| x[id as usize]);
                        *out = action(values, &self.moments[j], self.inv[j], self.lambda, self.mu);
                    }
                });
            }
        });
        self.ptr
            .windows(2)
            .map(|p| {
                let mut row = [0.; 3];
                for &slot in &self.incident[p[0] as usize..p[1] as usize] {
                    let v = workspace[slot as usize / 27][slot as usize % 27];
                    for j in 0..3 {
                        row[j] += v[j];
                    }
                }
                row
            })
            .collect()
    }
}

// One process per operator. Immutable geometry and incidence stay resident.
// Requests carry only three scalars per active cardinal coefficient.
pub(crate) fn run() -> Result<()> {
    let mut input = io::stdin().lock();
    let mut output = io::stdout().lock();
    let mut size = [0; 4];
    input
        .read_exact(&mut size)
        .map_err(|_| "missing THB setup size")?;
    let len = u32::from_le_bytes(size) as usize;
    if len > 100_000_000 {
        return Err("THB action buffer budget exceeded");
    }
    let mut buf = vec![0; len];
    input.read_exact(&mut buf).map_err(|_| "short THB setup")?;
    let op = Operator::read(&mut Input(&buf))?;
    let mut work = vec![[[0.; 3]; 27]; op.nodes.len()];
    let n = op.ptr.len() - 1;
    buf.resize(n * 24, 0);
    let mut x = vec![[0.; 3]; n];
    while input.read(&mut buf[..1]).map_err(|_| "read THB action")? != 0 {
        input
            .read_exact(&mut buf[1..])
            .map_err(|_| "short THB vector")?;
        let mut b = Input(&buf);
        for v in &mut x {
            *v = b.vector()?;
        }
        let y = op.apply(&x, &mut work);
        for (dst, &v) in buf.chunks_exact_mut(8).zip(y.iter().flatten()) {
            if !v.is_finite() {
                return Err("nonfinite THB action");
            }
            dst.copy_from_slice(&v.to_le_bytes());
        }
        output
            .write_all(&buf)
            .and_then(|_| output.flush())
            .map_err(|_| "write THB action")?;
    }
    Ok(())
}
