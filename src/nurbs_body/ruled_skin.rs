//! Rejoin adjacent tensor strips of a single design wall.
//! Keep each span and both end traces. Only the derived display view changes.
use super::*;
use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    exact::{bezier::Q, vector::encode_homogeneous_q},
};

fn end(f: &ShellFace, hi: bool) -> Option<std::ops::Range<usize>> {
    let [p, q] = f.degrees;
    if q == 0 || p < 2 || f.controls.iter().any(|h| h[3] <= 0) {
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
    let mut stop = i + 1;
    for k in ids {
        if k != stop {
            return None;
        }
        stop += 1;
    }
    Some(i..stop)
}

fn join(a: &mut ShellFace, b: &ShellFace) -> Option<()> {
    if a.degrees != b.degrees || a.same_sense != b.same_sense || a.feature != b.feature {
        return None;
    }
    let (i, j) = (end(a, true)?, end(b, false)?);
    if !a.loop_edges[i.clone()]
        .iter()
        .map(|&(e, d)| (e, !d))
        .eq(b.loop_edges[j.clone()].iter().rev().copied())
    {
        return None;
    }
    // A single projective gauge per strip preserves both rational
    // maps. Equal Euclidean seam points alone are insufficient.
    let width = a.net_shape()[1];
    if width != b.net_shape()[1] {
        return None;
    }
    let transverse = if width == a.degrees[1] + 1 {
        [vec![Ratio::zero(); width], vec![Ratio::one(); width]].concat()
    } else {
        let k = &a.knots.as_ref()?[1];
        if k != &b.knots.as_ref()?[1] {
            return None;
        }
        k.clone()
    };
    let seam = a.controls.len() - width;
    let scaled = |f: &ShellFace, k: usize| {
        let w = f.controls[k][3];
        f.controls
            .iter()
            .map(|h| h.map(|n| Q::new(n.into(), w.into())))
            .collect::<Vec<_>>()
    };
    let mut net = scaled(a, seam);
    let next = scaled(b, 0);
    if net[seam..] != next[..width] {
        return None;
    }
    net.extend_from_slice(&next[width..]);
    let controls = encode_homogeneous_q(&net).ok()?;
    let p = a.degrees[0];
    let n = (net.len() / width - 1) / p;
    let mut knots = vec![];
    for k in 0..=n {
        knots.extend(vec![
            Ratio::new(k as i128, n as i128).ok()?;
            p + usize::from(k == 0 || k == n)
        ]);
    }
    a.knots = Some([knots, transverse]);
    a.controls = controls;
    let ring = |k: usize| (j.start + k) % b.loop_edges.len();
    a.loop_edges.splice(
        i.clone(),
        (j.len()..b.loop_edges.len()).map(|k| b.loop_edges[ring(k)]),
    );
    a.loop_sides.splice(
        i.clone(),
        (j.len()..b.loop_edges.len()).map(|k| b.loop_sides[ring(k)]),
    );
    Some(())
}

pub(super) fn group(body: &NurbsBody, shell: &mut BoundaryShell, regions: &mut Vec<usize>) {
    let mut i = 0;
    while i < shell.faces.len() {
        let a = &body.boundary_regions[regions[i]];
        // Keep singular contact charts separate. Joining their rational
        // strips can invalidate host mass integration at the contact rail.
        if a.metadata.field("contact_rails").is_ok() {
            i += 1;
            continue;
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rational_strip_gauges_and_incompatible_traces() {
        let mut seed = 0x7d09_u64;
        for i in 0..50 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let scale = (seed % 11 + 1) as i64;
            let shift = (seed >> 32) as i64 % 1000 - 500;
            let strip = |start: i64, gauge: i64| {
                let mut controls = vec![];
                for u in start..=start + 2 {
                    for (y, z, w) in [(0, 0, 1), (1, 0, 1), (2, 2, 2)] {
                        let mut p = [(u * scale + shift) * w, y * scale, z * scale];
                        p.rotate_left(i % 3);
                        controls.push([p[0], p[1], p[2], w].map(|v| v * gauge));
                    }
                }
                ShellFace {
                    feature: "wall".into(),
                    block: start.to_string(),
                    side: String::new(),
                    degrees: [2, 2],
                    controls,
                    loop_edges: if start == 0 {
                        vec![(0, true), (1, true), (2, true), (3, true)]
                    } else {
                        vec![(4, true), (5, true), (6, true), (1, false)]
                    },
                    loop_sides: vec![0, 1, 2, 3],
                    same_sense: true,
                    knots: None,
                }
            };
            let mut a = strip(0, scale);
            let mut b = strip(2, scale + 1);
            let before = a.controls.clone();
            b.controls[1] = b.controls[1].map(|n| 2 * n);
            assert!(join(&mut a, &b).is_none());
            assert_eq!(a.controls, before);
            let b = strip(2, scale + 1);
            join(&mut a, &b).unwrap();
            assert_eq!(a.net_shape(), [5, 3]);
            assert!(!a.loop_edges.iter().any(|e| e.0 == 1));
            for (j, (p, h)) in a
                .controls
                .iter()
                .zip(before.iter().chain(&b.controls[3..]))
                .enumerate()
            {
                assert_eq!(p[3], a.controls[0][3] * if j % 3 == 2 { 2 } else { 1 });
                for k in 0..4 {
                    assert_eq!(p[k] * h[3], h[k] * p[3]);
                }
            }
        }
    }
}
