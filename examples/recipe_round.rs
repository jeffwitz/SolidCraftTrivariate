//! Offline readback of an isolated whole stock round in its sketch frame.
use solidcraft_trivariate::{
    analysis_round::{plan, Location, Request},
    exact::bezier::Q,
};
use std::{
    io::{self, Write},
    str::FromStr,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [a, b, h, r, stock, op, w0, w1, w2, w3] = &args[..] else {
        return Err("A B H R stock round wall0 wall1 wall2 wall3".into());
    };
    let mesh = plan(&Request {
        stock,
        treatment: op,
        walls: [w0, w1, w2, w3],
        lengths: [Q::from_str(a)?, Q::from_str(b)?, Q::from_str(h)?],
        radius: Q::from_str(r)?,
        max_elements: 12000,
        max_kappa: Q::from_integer(50.into()),
    })?;
    let mut out = io::BufWriter::new(io::stdout().lock());
    let [nx, ny, nz] = mesh.counts;
    writeln!(out, "{nx} {ny} {nz}")?;
    for (loc, e) in mesh.cells {
        let [s, i, j, k] = match loc {
            Location::Core([i, j, k]) => [0, i, j, k],
            Location::Rim {
                side,
                interval,
                strip,
            } => [1, side, interval, strip],
        };
        write!(
            out,
            "{s} {i} {j} {k} {} {}",
            e.proof.det_lower, e.proof.kappa2_squared_upper
        )?;
        for p in &e.net {
            for v in p {
                write!(out, " {v}")?;
            }
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok(())
}
