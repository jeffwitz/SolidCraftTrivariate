//! Locate sharp concavities between exterior charts for analysis only.
//! A common midpoint and endpoints are a grading heuristic on an already
//! sewn solid. They never establish sewing or introduce constraints.
use super::*;
use solidcraft_trivariate::exact::vector::{cross3_q, dot3_q};

type Point = [Q; 3];
struct Side<'a> {
    face: &'a BoundaryRegion,
    across: usize,
    station: Q,
    normal: Point,
    inward: Point,
}

fn collect<'a>(
    body: &'a WideNurbsBody,
    r: &'a BoundaryRegion,
    sides: &mut BTreeMap<[Point; 3], Vec<Side<'a>>>,
) -> Result<()> {
    let v = body.parent(&r.parent_id)?;
    let tangents = tangent_axes(r.axis);
    for i in 0..2 {
        let across = tangents[i];
        let along = tangents[1 - i];
        let [lo, hi] = r.domain[1 - i];
        let mut cuts = BTreeSet::from([q(lo), q(hi)]);
        cuts.extend(
            v.knots[along]
                .iter()
                .copied()
                .map(q)
                .filter(|x| *x > q(lo) && *x < q(hi)),
        );
        for (lo, hi) in cuts.iter().zip(cuts.iter().skip(1)) {
            let mid = (lo + hi) / int(2);
            for end in 0..2 {
                let at = r.domain[i][end];
                let eval = |s| {
                    let mut param = [at; 3].map(q);
                    param[r.axis] = int(r.upper as i128);
                    param[along] = s;
                    v.evaluate_rational(param)
                        .map_err(|e| format!("boundary derivative {e:?}"))
                };
                let sample = eval(mid.clone())?;
                let mut key = [
                    eval(lo.clone())?.point,
                    sample.point,
                    eval(hi.clone())?.point,
                ];
                if key[0] > key[2] {
                    key.reverse()
                }
                let d = sample.derivatives;
                let mut normal = cross3_q(&d[(r.axis + 1) % 3], &d[(r.axis + 2) % 3]);
                if !r.upper {
                    normal = normal.map(|x| -x)
                }
                let mut inward = d[across].clone();
                if end == 1 {
                    inward = inward.map(|x| -x)
                }
                sides.entry(key).or_default().push(Side {
                    face: r,
                    across,
                    station: q(at),
                    normal,
                    inward,
                });
            }
        }
    }
    Ok(())
}

pub(super) fn mark(body: &WideNurbsBody, marks: &mut Lines) -> Result<()> {
    let mut sides = BTreeMap::new();
    for b in &body.boundary_regions {
        collect(body, &b.region, &mut sides)?;
    }
    for group in sides.values() {
        let [a, b] = group.as_slice() else { continue };
        // Both rays into the trimmed faces lie outside the other face's
        // material half-space. A tangent continuation gives a zero dot.
        if dot3_q(&a.normal, &b.inward).is_positive() && dot3_q(&b.normal, &a.inward).is_positive()
        {
            for s in group {
                let m = marks.entry(s.face.parent_id.clone()).or_default();
                m[s.face.axis].insert(int(s.face.upper as i128));
                m[s.across].insert(s.station.clone());
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::Construction};

    fn changed(body: &WideNurbsBody) -> Result<bool> {
        let p = Study {
            fixed: vec![],
            loads: vec![],
            body_force: [0.; 3],
            young: 1.,
            poisson: 0.,
            spacing: 12.,
            depth: 3,
            order: 6,
        };
        let plans = |shoulders| align(body, &p, &[], Grading::Supports { shoulders }, p.spacing);
        Ok(plans(true)?.0 != plans(false)?.0)
    }

    #[test]
    fn sharp_ridges_exclude_convex_bevels() -> Result<()> {
        let raw =
            include_str!("../../../../../../tests/regressions/edge_layers/y_trois_chanfreins_un_coin.export.json");
        let body = Construction::plan(&parse(raw)?)?.build()?;
        let mut lines = Lines::new();
        mark(&body, &mut lines)?;
        assert!(lines.is_empty());
        assert!(!changed(&body)?);
        Ok(())
    }

    #[test]
    fn sharp_ridges_survive_finishing() -> Result<()> {
        for raw in [
            include_str!("../../../../../../tests/regressions/edge_layers/y_marche_aretes_verticales_R3.export.json"),
            include_str!("../../../../../../tests/regressions/edge_layers/g_nervure_pied_R1.export.json"),
        ] {
            let body = Construction::plan(&parse(raw)?)?.build()?;
            let mut old = Lines::new();
            edges::shoulders(&body, &mut old);
            let mut m = Lines::new();
            mark(&body, &mut m)?;
            eprintln!(
                "{} parents {} partial {} ridges",
                body.parents.len(),
                old.len(),
                m.len()
            );
            assert!(!m.is_empty() && m != old);
            assert!(changed(&body)?);
            let mut seed = 58231u64;
            for i in 0..25 {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                let mut b = body.clone();
                for p in &mut b.parents {
                    for h in &mut p.controls {
                        h[..3].rotate_left(i % 3);
                        for j in 0..3 {
                            h[j] = h[j] * (1 + (seed % 5) as i128)
                                + h[3] * ((seed >> (8 * j)) % 21) as i128;
                        }
                    }
                }
                b.boundary_regions.reverse();
                let mut moved = Lines::new();
                mark(&b, &mut moved)?;
                assert_eq!(moved, m);
            }
        }
        Ok(())
    }
}
