//! Private integration stream for scripts/experiments/mixed_physical.py.
//! Only a fresh direct plan can supply the section and round certificates.
use num_traits::{ToPrimitive, Zero};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::parse,
    section_patches::{
        mixed_sweep::{
            direct,
            post::{Spline, H},
            Kind,
        },
        PocketFrame,
    },
};
use std::{
    collections::BTreeSet,
    env, fs,
    io::{self, Write},
};
type Error = Box<dyn std::error::Error>;
type P = [Q; 3];

// x, minus depth, height. Positive determinant with the clamp normal last.
fn local(f: &PocketFrame, p: &P) -> P {
    let dot = |v: &P| (0..3).map(|k| (&p[k] - &f.origin[k]) * &v[k]).sum::<Q>();
    [dot(&f.x_axis), -dot(&f.normal), dot(&f.y_axis)]
}

fn project(f: &PocketFrame, h: &H) -> P {
    local(f, &std::array::from_fn(|i| &h[i] / &h[3]))
}

// Rectangular sections with cubic graphs. Match all Bernstein rows, even
// when a rational gauge changes speed. W depends on height index only.
// A prism uses the two inclined rails in increasing physical sweep order.
fn rails(kind: Kind, weights: &[&Q], p: &[P]) -> Result<[[Q; 4]; 5], Error> {
    let n = match (kind, p.len()) {
        (Kind::Hex, 16) | (Kind::Prism { .. }, 20) => 2,
        (Kind::Hex, 64) | (Kind::Prism { .. }, 40) => 4,
        _ => return Err("invalid section lattice".into()),
    };
    let mut a = std::array::from_fn(|_| std::array::from_fn(|_| Q::zero()));
    for i in 0..4 {
        let (first, rows, rev) = match kind {
            Kind::Hex => (n * n * i, n, false),
            Kind::Prism { right } => {
                let j = if right { 3 - i } else { i };
                (n * (j * (j + 1) / 2), j + 1, right)
            }
        };
        let row = |j: usize| first + n * (if rev { rows - 1 - j } else { j });
        let h = row(0);
        let b = &p[h];
        for (r, x) in
            a.iter_mut()
                .zip([&b[0], &p[h + n - 1][1], &b[1], &b[2], &p[row(rows - 1)][2]])
        {
            r[i] = x.clone();
        }
        for j in 0..rows {
            for k in 0..n {
                let id = row(j) + k;
                let v = &p[id];
                let gauge = if kind == Kind::Hex {
                    weights[j * n]
                } else {
                    weights[0]
                };
                if weights[id] != gauge
                    || v[0] != b[0]
                    || v[1] != p[h + k][1]
                    || v[2] != p[row(j)][2]
                    || (k > 0 && v[1] >= p[id - 1][1])
                    || (j > 0 && v[2] <= p[row(j - 1)][2])
                {
                    return Err("unsupported mixed section".into());
                }
            }
        }
    }
    if a[0].windows(2).any(|p| p[0] >= p[1]) {
        return Err("nonmonotone sweep".into());
    }
    Ok(a)
}

// Reunite subwindows of the same warped source chart. The native miter
// certificate guarantees an axis-aligned rectangle at each height. Its
// two opposite corners determine which of the four sides move.
fn round(out: &mut impl Write, plan: &direct::Plan, parent: usize) -> Result<(), Error> {
    let p: Vec<_> = plan
        .net(&plan.cells[parent])
        .iter()
        .map(|x| local(plan.sweep_frame(), x))
        .collect();
    let mut values = vec![&p[0][2], &p[9][2]];
    let r = &p[9][2] - &p[0][2];
    if r <= Q::zero() {
        return Err("bad round height".into());
    }
    for (a, l, h) in [(0, 0, 36), (1, 2, 0)] {
        let d = &p[l + 9][a] - &p[l][a];
        let e = &p[h][a] - &p[h + 9][a];
        if (!d.is_zero() && d != r) || (!e.is_zero() && e != r) || p[h + 9][a] <= p[l + 9][a] {
            return Err("bad round section".into());
        }
        values.extend([&p[l][a], &p[h][a], &p[l + 9][a], &p[h + 9][a]]);
    }
    write!(out, "R")?;
    for v in values {
        write!(out, " {v}")?
    }
    writeln!(out)?;
    Ok(())
}

fn section(out: &mut impl Write, kind: Kind, weights: &[&Q], p: &[P]) -> Result<(), Error> {
    write!(out, "S")?;
    for x in rails(kind, weights, p)?.iter().flatten() {
        write!(out, " {x}")?;
    }
    writeln!(out)?;
    Ok(())
}

pub fn emit(
    out: &mut impl Write,
    plan: &direct::Plan,
    s: Option<Spline>,
    raw: bool,
    strips: bool,
) -> Result<(), Error> {
    let f = plan.sweep_frame();
    if f.y_axis[2] != Q::from_integer(1.into()) {
        return Err("positive extrusion height required".into());
    }
    write!(
        out,
        "N {} {} {} {}",
        s.as_ref().map_or(plan.cells.len(), |a| a.elements.len()),
        plan.joins.iter().filter(|j| j.partial).count(),
        plan.volume,
        plan.volume_pi
    )?;
    for v in [&f.x_axis, &f.normal, &f.y_axis, &f.origin] {
        for x in v {
            write!(out, " {x}")?
        }
    }
    writeln!(out)?;
    let Some(s) = s else {
        if raw {
            return Err("raw diagnostic requires an extracted net".into());
        }
        let restored = if strips {
            Some(plan.local_strips(4096, None)?.restore(plan)?)
        } else {
            None
        };
        for (i, c) in plan.cells.iter().enumerate() {
            if c.weights.len() == 48 {
                round(out, plan, i)?;
                continue;
            }
            let net = restored
                .as_ref()
                .map_or_else(|| plan.net(c), |nets| nets[i].clone());
            let p: Vec<_> = net.iter().map(|x| local(f, x)).collect();
            let weights = c.weights.iter().collect::<Vec<_>>();
            section(out, c.kind, &weights, &p)?;
        }
        writeln!(out, "E")?;
        return Ok(());
    };
    let mut rounded = BTreeSet::new();
    for e in &s.elements {
        let h = s.bernstein(e);
        if h.iter().any(|v| v[3] <= Q::zero()) {
            return Err("nonpositive weight".into());
        }
        let p: Vec<_> = h.iter().map(|x| project(f, x)).collect();
        if raw {
            write!(out, "B")?;
            for (v, w) in p.iter().zip(&h) {
                for x in v.iter().chain([&w[3]]) {
                    write!(out, " {}", x.to_f64().ok_or("not representable")?)?;
                }
            }
            writeln!(out)?;
        }
        if plan.cells[e.parent].weights.len() == 48 {
            if rounded.insert(e.parent) {
                round(out, plan, e.parent)?;
            }
        } else {
            let weights = h.iter().map(|pt| &pt[3]).collect::<Vec<_>>();
            section(out, e.kind, &weights, &p)?;
        }
    }
    writeln!(out, "E")?;
    Ok(())
}

fn main() -> Result<(), Error> {
    let mut args = env::args().skip(1);
    let doc = parse(&fs::read_to_string(
        args.next().ok_or("expected native history")?,
    )?)?;
    let plan = direct::from_operations(&doc)?;
    let mut raw = false;
    let mut compatible = false;
    let mut partial = false;
    let mut strips = false;
    for arg in args {
        match arg.as_str() {
            "--compatible" => compatible = true,
            "--raw" => raw = true,
            "--partial" => partial = true,
            "--strips" => strips = true,
            _ => return Err("expected --partial, --strips, --compatible or --raw".into()),
        }
    }
    if strips && partial {
        return Err("choose strips or partial".into());
    }
    let s = match (partial || strips, compatible) {
        (true, false) => None,
        (false, true) => Some(plan.compatible(4096)?),
        (false, false) => Some(plan.prepare(4096)?.extract()?),
        _ => return Err("choose one integration source".into()),
    };
    let mut out = io::BufWriter::new(io::stdout().lock());
    emit(&mut out, &plan, s, raw, strips)?;
    Ok(out.flush()?)
}
