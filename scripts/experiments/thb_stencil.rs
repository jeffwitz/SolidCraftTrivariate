//! Row-owned parallel assembly for the pilot. Coefficients and local ordering
//! are those of physical_grid.stencil_blocks, including the half diagonal.
use super::{Input, Moments, Result};
use std::io::{self, Read, Write};

const WIDTH: usize = 27 * 9;
use super::action::offset as slot;

// Keep one reference row in cache while visiting a tile of global nodes.
// Each node has at most one incident leaf per local Q2 position.
fn tile(
    entries: &[[u32; 27]],
    nodes: &[[u32; 27]],
    m: &[Moments],
    coef: &[f64],
    out: &mut Vec<u8>,
) -> Result<()> {
    let mut columns = vec![[u32::MAX; 63]; entries.len()];
    let mut blocks = vec![[[0.; 9]; 63]; entries.len()];
    for i in 0..27 {
        let n = (27 - i) * 9;
        let begin = (i * (55 - i) / 2) * 9 * 125;
        for (r, leaves) in entries.iter().enumerate() {
            if leaves[i] == u32::MAX {
                continue;
            }
            let cell = leaves[i] as usize;
            let col = &mut columns[r];
            let mut acc = [0.; WIDTH];
            for (&moment, c) in m[cell].iter().zip(coef[begin..].chunks_exact(n)) {
                for (dst, val) in acc[..n].iter_mut().zip(c) {
                    *dst += moment * val;
                }
            }
            for j in i..27 {
                let at = slot(j) - slot(i);
                let id = nodes[cell][j];
                if col[at] != u32::MAX && col[at] != id {
                    return Err("invalid pilot node incidence");
                }
                col[at] = id;
                for k in 0..9 {
                    blocks[r][at][k] += acc[(j - i) * 9 + k];
                }
            }
        }
    }
    for (col, values) in columns.into_iter().zip(blocks) {
        let src = col[0];
        for (id, v) in col.into_iter().zip(values) {
            if id == u32::MAX {
                continue;
            }
            out.extend_from_slice(&src.to_le_bytes());
            out.extend_from_slice(&id.to_le_bytes());
            for x in v {
                out.extend_from_slice(&x.to_le_bytes());
            }
        }
    }
    Ok(())
}

pub fn run() -> Result<()> {
    let mut bytes = vec![];
    io::stdin()
        .take(100_000_001)
        .read_to_end(&mut bytes)
        .map_err(|_| "read THB stencil")?;
    let b = &mut Input(&bytes);
    let threads = b
        .index()?
        .min(std::thread::available_parallelism().map_or(1, usize::from));
    let n = b.index()?;
    let count = b.index()?;
    if !(1..=80000).contains(&n) || !(1..=80000).contains(&count) || threads == 0 {
        return Err("invalid pilot budget");
    }
    let mut entries = vec![[u32::MAX; 27]; n];
    let mut nodes = vec![[0u32; 27]; count];
    for (cell, ids) in nodes.iter_mut().enumerate() {
        for (i, j) in ids.iter_mut().enumerate() {
            let id = b.index()?;
            let slot = &mut entries.get_mut(id).ok_or("invalid pilot node")?[i];
            if *slot != u32::MAX {
                return Err("duplicate pilot leaf");
            }
            *slot = cell as u32;
            *j = id as u32;
        }
    }
    let mut m = vec![[0.; 125]; count];
    for x in m.iter_mut().flatten() {
        *x = b.real()?;
    }
    let coef = (0..125 * 378 * 9)
        .map(|_| b.real())
        .collect::<Result<Vec<_>>>()?;
    if !b.0.is_empty() {
        return Err("trailing THB stencil bytes");
    }
    drop(bytes);
    let compute = |batch: &[[u32; 27]]| {
        let mut buf = vec![];
        for e in batch.chunks(64) {
            tile(e, &nodes, &m, &coef, &mut buf)?;
        }
        Ok(buf)
    };
    let mut output = io::BufWriter::new(io::stdout().lock());
    std::thread::scope(|s| -> Result<()> {
        let jobs = entries
            .chunks(n.div_ceil(threads))
            .map(|batch| s.spawn(move || compute(batch)))
            .collect::<Vec<_>>();
        for job in jobs {
            output
                .write_all(&job.join().map_err(|_| "pilot worker panic")??)
                .map_err(|_| "write THB stencil")?;
        }
        output.flush().map_err(|_| "flush THB stencil")
    })
}
