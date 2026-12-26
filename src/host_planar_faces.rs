//! Build a host presentation from kernel-approved planar face memberships.
//! The audited block shell and its STEP exchange representation stay available.
use crate::boundary_shell::{BoundaryShell, ShellControl, ShellFace};
use crate::constraint_system::Ratio;
use std::collections::{BTreeMap, BTreeSet};

type Loop = Vec<(usize, bool)>;
pub(crate) struct PlanePresentation {
    pub normal: (usize, bool),
    pub holes: Vec<Vec<(usize, bool)>>,
}

/// Return the exact axis-aligned carrier and the sign of the parameterized
/// surface normal. Rank is established from any nondegenerate control-grid
/// rectangle, so a collapsed first corner does not hide a planar flank.
pub(crate) fn exact_axis_plane<C: ShellControl>(
    face: &ShellFace<C>,
) -> Option<(usize, Ratio, bool)> {
    let [nu, nv] = face.net_shape();
    let (p, q) = (nu - 1, nv - 1);
    let points = face
        .controls
        .iter()
        .map(|h| {
            if h[3].wide() <= 0 {
                return None;
            }
            Some([
                Ratio::new(h[0].wide(), h[3].wide()).ok()?,
                Ratio::new(h[1].wide(), h[3].wide()).ok()?,
                Ratio::new(h[2].wide(), h[3].wide()).ok()?,
            ])
        })
        .collect::<Option<Vec<_>>>()?;
    let at = |i: usize, j: usize| points[i * (q + 1) + j];
    let mut fixed = None;
    for axis in 0..3 {
        let coordinate = points.first()?[axis];
        if points.iter().all(|point| point[axis] == coordinate) {
            if fixed.is_some() {
                return None;
            }
            fixed = Some((axis, coordinate));
        }
    }
    let (axis, coordinate) = fixed?;
    let a = (axis + 1) % 3;
    let b = (axis + 2) % 3;
    let mut orientation = None;
    'grid: for i0 in 0..=p {
        for i1 in i0 + 1..=p {
            for j0 in 0..=q {
                for j1 in j0 + 1..=q {
                    let base = at(i0, j0);
                    let u = at(i1, j0);
                    let v = at(i0, j1);
                    let du_a = u[a].checked_sub(base[a]).ok()?;
                    let du_b = u[b].checked_sub(base[b]).ok()?;
                    let dv_a = v[a].checked_sub(base[a]).ok()?;
                    let dv_b = v[b].checked_sub(base[b]).ok()?;
                    let cross = du_a
                        .checked_mul(dv_b)
                        .ok()?
                        .checked_sub(du_b.checked_mul(dv_a).ok()?)
                        .ok()?;
                    if cross != Ratio::new(0, 1).ok()? {
                        orientation = Some(cross.cmp_value(&Ratio::new(0, 1).ok()?).is_gt());
                        break 'grid;
                    }
                }
            }
        }
    }
    if orientation.is_none() {
        // Every grid corner is flat (a corner on a straight boundary): the
        // signed area of the control boundary polygon gives the sense.
        let ring: Vec<_> = (0..p)
            .map(|i| at(i, 0))
            .chain((0..q).map(|j| at(p, j)))
            .chain((1..=p).rev().map(|i| at(i, q)))
            .chain((1..=q).rev().map(|j| at(0, j)))
            .collect();
        let mut area = Ratio::new(0, 1).ok()?;
        for k in 0..ring.len() {
            let (s, t) = (ring[k], ring[(k + 1) % ring.len()]);
            let term = s[a]
                .checked_mul(t[b])
                .ok()?
                .checked_sub(s[b].checked_mul(t[a]).ok()?)
                .ok()?;
            area = area.checked_add(term).ok()?;
        }
        if area != Ratio::new(0, 1).ok()? {
            orientation = Some(area.cmp_value(&Ratio::new(0, 1).ok()?).is_gt());
        }
    }
    Some((axis, coordinate, orientation?))
}

fn plane<C: ShellControl>(face: &ShellFace<C>) -> Option<(usize, bool)> {
    let (axis, _, positive) = exact_axis_plane(face)?;
    Some((axis, positive == face.same_sense))
}

fn perimeter<C: ShellControl>(
    shell: &BoundaryShell<C>,
    members: &[usize],
) -> Option<(Loop, Vec<Loop>)> {
    let mut directions = BTreeMap::<usize, Vec<bool>>::new();
    for &f in members {
        for &(e, d) in &shell.faces[f].loop_edges {
            directions.entry(e).or_default().push(d);
        }
    }
    let mut next = BTreeMap::new();
    for (e, ds) in directions {
        match ds.as_slice() {
            [f, b] if f != b => continue,
            [d] => {
                let [a, b] = shell.edges[e].vertices;
                let (start, end) = if *d { (a, b) } else { (b, a) };
                if next.insert(start, (end, e, *d)).is_some() {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let mut rings = Vec::new();
    while let Some(&first) = next.keys().next() {
        let mut cursor = first;
        let mut ring = Vec::new();
        loop {
            let (end, e, d) = next.remove(&cursor)?;
            ring.push((e, d));
            cursor = end;
            if cursor == first {
                break;
            }
        }
        if ring.len() < 3 {
            return None;
        }
        rings.push(ring);
    }
    let outer = if rings.len() == 1 {
        0
    } else {
        // On a connected embedded planar face, an inner wire cannot extend
        // beyond the outer wire. A vertex strictly outside every other
        // wire's control hull in one direction therefore identifies it.
        (0..rings.len()).find(|&i| {
            rings[i].iter().any(|&(e, forward)| {
                let edge = &shell.edges[e];
                let vertex = shell.vertices[edge.vertices[usize::from(!forward)]];
                (0..3).any(|axis| {
                    [false, true].into_iter().any(|high| {
                        rings
                            .iter()
                            .enumerate()
                            .filter(|(j, _)| *j != i)
                            .flat_map(|(_, r)| r.iter())
                            .flat_map(|&(other, _)| shell.edges[other].controls.iter())
                            .all(|h| {
                                let a = num_bigint::BigInt::from(vertex[axis]) * h[3].wide();
                                let b = num_bigint::BigInt::from(vertex[3]) * h[axis].wide();
                                if high {
                                    a > b
                                } else {
                                    a < b
                                }
                            })
                    })
                })
            })
        })?
    };
    let outer_ring = rings.remove(outer);
    Some((outer_ring, rings))
}

/// One connected, verified planar design face in the host presentation.
pub struct DesignFaceGroup {
    pub owner: String,
    pub member_faces: Vec<usize>,
    pub perimeter_edges: Vec<usize>,
    outer: Loop,
    presentation: PlanePresentation,
}

pub fn design_face_groups(
    shell: &BoundaryShell,
    owners: &[Option<String>],
) -> Result<Vec<DesignFaceGroup>, &'static str> {
    groups(shell, owners)
}
fn groups<C: ShellControl>(
    shell: &BoundaryShell<C>,
    owners: &[Option<String>],
) -> Result<Vec<DesignFaceGroup>, &'static str> {
    if owners.len() != shell.faces.len() {
        return Err("design-face ownership count mismatch");
    }
    let mut adj = BTreeMap::<usize, Vec<usize>>::new();
    for (f, face) in shell.faces.iter().enumerate() {
        for &(e, _) in &face.loop_edges {
            adj.entry(e).or_default().push(f);
        }
    }
    let mut used = BTreeSet::new();
    let mut groups = Vec::new();
    for (f, owner) in owners.iter().enumerate() {
        let Some(owner) = owner else { continue };
        if !used.insert(f) {
            continue;
        }
        let Some(normal) = plane(&shell.faces[f]) else {
            continue;
        };
        let mut members = vec![f];
        let mut index = 0;
        while index < members.len() {
            for &(e, _) in &shell.faces[members[index]].loop_edges {
                for &g in &adj[&e] {
                    if owners[g].as_ref() == Some(owner)
                        && plane(&shell.faces[g]) == Some(normal)
                        && used.insert(g)
                    {
                        members.push(g);
                    }
                }
            }
            index += 1;
        }
        if members.len() < 2 {
            continue;
        }
        if let Some((ring, holes)) = perimeter(shell, &members) {
            let perimeter_edges = ring
                .iter()
                .chain(holes.iter().flatten())
                .map(|e| e.0)
                .collect();
            groups.push(DesignFaceGroup {
                owner: owner.clone(),
                member_faces: members,
                perimeter_edges,
                outer: ring,
                presentation: PlanePresentation { normal, holes },
            });
        }
    }
    Ok(groups)
}

pub(crate) fn group(
    shell: &mut BoundaryShell,
    owners: &[Option<String>],
) -> Result<BTreeMap<usize, PlanePresentation>, &'static str> {
    group_indexed(shell, owners).map(|(planes, _)| planes)
}

/// `group`, also returning the original index of every remaining face (a
/// merged face keeps the index of its first member).
pub(crate) fn group_indexed<C: ShellControl>(
    shell: &mut BoundaryShell<C>,
    owners: &[Option<String>],
) -> Result<(BTreeMap<usize, PlanePresentation>, Vec<usize>), &'static str> {
    let mut replacements = BTreeMap::new();
    let mut drop = BTreeSet::new();
    for group in groups(shell, owners)? {
        let f = group.member_faces[0];
        shell.faces[f].loop_edges = group.outer;
        shell.faces[f].loop_sides.clear();
        shell.faces[f].feature = group.owner;
        shell.faces[f].same_sense = true;
        replacements.insert(f, group.presentation);
        drop.extend(group.member_faces.into_iter().skip(1));
    }
    let mut indices = BTreeMap::new();
    for i in 0..shell.faces.len() {
        if !drop.contains(&i) {
            indices.insert(i, indices.len());
        }
    }
    for c in &mut shell.components {
        *c = c.iter().filter_map(|i| indices.get(i).copied()).collect();
    }
    let mut i = 0;
    shell.faces.retain(|_| {
        i += 1;
        !drop.contains(&(i - 1))
    });
    let kept = indices.keys().copied().collect();
    Ok((
        replacements
            .into_iter()
            .map(|(i, n)| (indices[&i], n))
            .collect(),
        kept,
    ))
}
