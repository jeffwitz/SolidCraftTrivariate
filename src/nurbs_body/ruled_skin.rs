//! Rejoin adjacent polynomial strips of a single ruled design wall.
//! Keep each span and both end traces. Only the derived display view changes.
use super::*;
use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    exact::{bezier::Q, vector::encode_homogeneous_q},
};

fn end(f: &ShellFace, hi: bool) -> Option<usize> {
    let [p, q] = f.degrees;
    if q != 1
        || p < 2
        || f.net_shape()[1] != 2
        || f.controls.iter().any(|h| h[3] != f.controls[0][3])
    {
        return None;
    }
    if let Some(k) = &f.knots {
        let t = &k[0];
        let inner = &t[p + 1..t.len() - p - 1];
        if inner.len() % p != 0 || inner.chunks(p).any(|s| s.iter().any(|v| v != &s[0])) {
            return None;
        }
    }
    let slot = if hi { 1 } else { 3 };
    let slot = if f.same_sense { slot } else { 3 - slot };
    let mut ids = f
        .loop_sides
        .iter()
        .enumerate()
        .filter(|(_, s)| **s == slot)
        .map(|(i, _)| i);
    let i = ids.next()?;
    ids.next().is_none().then_some(i)
}

fn join(a: &mut ShellFace, b: &ShellFace) -> Option<()> {
    if a.degrees != b.degrees || a.same_sense != b.same_sense || a.feature != b.feature {
        return None;
    }
    let (i, j) = (end(a, true)?, end(b, false)?);
    let (e, d) = a.loop_edges[i];
    if b.loop_edges[j] != (e, !d) {
        return None;
    }
    let point = |v: &[i64; 4]| v.map(|n| Q::new(n.into(), v[3].into()));
    if !a.controls[a.controls.len() - 2..]
        .iter()
        .map(point)
        .eq(b.controls[..2].iter().map(point))
    {
        return None;
    }
    let net: Vec<_> = a
        .controls
        .iter()
        .chain(&b.controls[2..])
        .map(point)
        .collect();
    let controls = encode_homogeneous_q(&net).ok()?;
    let p = a.degrees[0];
    let n = (net.len() / 2 - 1) / p;
    let mut knots = vec![];
    for k in 0..=n {
        knots.extend(vec![
            Ratio::new(k as i128, n as i128).ok()?;
            p + usize::from(k == 0 || k == n)
        ]);
    }
    a.knots = Some([
        knots,
        vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()],
    ]);
    a.controls = controls;
    let ring = |k: usize| (j + k) % b.loop_edges.len();
    a.loop_edges.splice(
        i..=i,
        (1..b.loop_edges.len()).map(|k| b.loop_edges[ring(k)]),
    );
    a.loop_sides.splice(
        i..=i,
        (1..b.loop_edges.len()).map(|k| b.loop_sides[ring(k)]),
    );
    Some(())
}

pub(super) fn group(body: &NurbsBody, shell: &mut BoundaryShell, regions: &mut Vec<usize>) {
    let mut i = 0;
    while i < shell.faces.len() {
        let a = &body.boundary_regions[regions[i]];
        if a.lineage
            .field("sketch_entity_id")
            .and_then(Json::text)
            .is_err()
        {
            i += 1;
            continue;
        }
        let mut merged = false;
        for j in i + 1..shell.faces.len() {
            let b = &body.boundary_regions[regions[j]];
            if a.lineage != b.lineage || a.metadata != b.metadata {
                continue;
            }
            let (left, right) = shell.faces.split_at_mut(j);
            if join(&mut left[i], &right[0]).is_none() {
                continue;
            }
            shell.faces.remove(j);
            regions.remove(j);
            for c in &mut shell.components {
                c.retain(|v| *v != j);
                for v in c {
                    if *v > j {
                        *v -= 1
                    }
                }
            }
            merged = true;
            break;
        }
        if !merged {
            i += 1
        }
    }
}
