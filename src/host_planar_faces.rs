//! Build a host presentation from kernel-approved planar face memberships.
//! The audited block shell and its STEP exchange representation stay available.
use crate::boundary_shell::{BoundaryShell, ShellFace};
use std::collections::{BTreeMap, BTreeSet};

type Loop = Vec<(usize, bool)>;
pub(crate) struct PlanePresentation {
    pub normal: (usize, bool),
    pub holes: Vec<Vec<(usize, bool)>>,
}

fn plane(face: &ShellFace) -> Option<(usize, bool)> {
    let [p, q] = face.degrees;
    let at = |i: usize, j: usize| face.controls[i * (q + 1) + j];
    let o = at(0, 0);
    let axis = (0..3).find(|&a| {
        face.controls
            .iter()
            .all(|h| i128::from(h[a]) * i128::from(o[3]) == i128::from(o[a]) * i128::from(h[3]))
    })?;
    let a = (axis + 1) % 3;
    let b = (axis + 2) % 3;
    let delta = |x: [i64; 4], c: usize| {
        i128::from(x[c]) * i128::from(o[3]) - i128::from(o[c]) * i128::from(x[3])
    };
    let primitive = |x: [i64; 4]| -> Option<[i128; 2]> {
        let v = [delta(x, a), delta(x, b)];
        let gcd = crate::exact::gcd_i128(v[0], v[1]);
        if gcd == 0 {
            return None;
        }
        Some([
            crate::exact::divide_by_gcd(v[0], gcd).ok()?,
            crate::exact::divide_by_gcd(v[1], gcd).ok()?,
        ])
    };
    let u = primitive(at(1, 0))?;
    let v = primitive(at(0, 1))?;
    let cross = u[0]
        .checked_mul(v[1])?
        .checked_sub(u[1].checked_mul(v[0])?)?;
    (cross != 0 && p > 0).then_some((axis, (cross > 0) == face.same_sense))
}

fn perimeter(shell: &BoundaryShell, members: &[usize]) -> Option<(Loop, Vec<Loop>)> {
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
                                let a = vertex[axis] * i128::from(h[3]);
                                let b = vertex[3] * i128::from(h[axis]);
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
    let mut replacements = BTreeMap::new();
    let mut drop = BTreeSet::new();
    for group in design_face_groups(shell, owners)? {
        let f = group.member_faces[0];
        shell.faces[f].loop_edges = group.outer;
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
    Ok(replacements
        .into_iter()
        .map(|(i, n)| (indices[&i], n))
        .collect())
}
