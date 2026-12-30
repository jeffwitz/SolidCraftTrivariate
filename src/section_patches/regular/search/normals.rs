//! Prefer a short connector normal to both sides of a curved strip.
//! Each proposed ray splits the opposite span at its own exact parameter.
//! Regularity, coverage and interface tests are unchanged.
use super::*;
use crate::exact::polynomial;
use cuts::Cut;
use num_traits::Signed;

fn insert(path: &mut Contour, at: &P, toward: &P) -> bool {
    if path.pieces.iter().any(|e| affine(&e.controls[0]) == *at) {
        return true;
    }
    for i in 0..path.pieces.len() {
        let q = &path.pieces[i].controls;
        let d: Vec<_> = q
            .iter()
            .map(|h| planar::orient(toward, at, &affine(h)) * &h[2])
            .collect();
        if d.iter().all(Signed::is_positive) || d.iter().all(Signed::is_negative) {
            continue;
        }
        let Some(roots) = polynomial::rational_contacts(&d) else {
            continue;
        };
        for r in roots
            .into_iter()
            .filter(|t| t.is_positive() && t < &Q::one())
        {
            let (_, right) = split_at(q, &r);
            if affine(&right[0]) == *at {
                return cuts::split_piece(path, i, &r) == *at;
            }
        }
    }
    false
}

pub(in crate::section_patches::regular) fn normals(
    cs: &[Contour],
) -> Result<ArrangementInput, &'static str> {
    let mut out = cs.to_vec();
    let mut marks = BTreeMap::new();
    let mut cuts = vec![];
    for (i, c) in cs.iter().enumerate() {
        for e in &c.pieces {
            let Some((origin, r)) = exact_circle(&e.controls) else {
                continue;
            };
            let p = affine(&e.controls[0]);
            marks
                .entry(origin)
                .or_insert_with(BTreeMap::new)
                .entry((i, r))
                .or_insert_with(Vec::new)
                .push(p);
        }
    }
    let mut seen = BTreeSet::new();
    for (origin, rings) in &marks {
        for ((i, r), pts) in rings {
            for (j, s) in rings.keys() {
                if i == j || r == s {
                    continue;
                }
                for p in pts {
                    let x = [0, 1].map(|d| &origin[d] + (&p[d] - &origin[d]) * s / r);
                    let mut key = [x.clone(), p.clone()];
                    key.sort();
                    if !seen.contains(&key) && insert(&mut out[*j], &x, origin) {
                        seen.insert(key);
                        cuts.push(Cut {
                            from: p.clone(),
                            to: x,
                        });
                    }
                }
            }
        }
    }
    if cuts.is_empty() {
        return Err("no common normal");
    }
    let input = ArrangementInput {
        contours: out,
        cuts,
        designated: Default::default(),
    };
    incidence::validate(&input)?;
    Ok(input)
}
