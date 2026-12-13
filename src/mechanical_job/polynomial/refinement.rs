use super::Result;
use crate::{
    bezier::RationalBezierMap,
    constraint_system::Ratio,
    nurbs_body::{geometry::stored, restricted_controls},
    nurbs_volume::{rational, BezierCellView},
};
use num_traits::ToPrimitive;

pub(super) struct Subcell {
    pub domain: [[Ratio; 2]; 3],
    pub geometry: RationalBezierMap,
    pub rails: Vec<[(usize, bool); 2]>,
}

pub(super) fn check_budget(count: usize, steps: usize, budget: usize) -> Result<()> {
    if steps == 0 {
        return Err("positive h subdivisions required");
    }
    let factor = steps
        .checked_pow(3)
        .ok_or("h-refined cell count overflow")?;
    if count
        .checked_mul(factor)
        .ok_or("h-refined cell count overflow")?
        > budget
    {
        return Err("uniform h refinement exceeds certified cell budget");
    }
    Ok(())
}

pub(super) fn subcells(
    source: &BezierCellView,
    bounds: [[Ratio; 2]; 3],
    rails: &[[(usize, bool); 2]],
    steps: usize,
) -> Result<Vec<Subcell>> {
    let degrees = source.block.degrees;
    if steps == 1 && bounds == source.domain {
        let controls = source
            .block
            .controls
            .iter()
            .map(|p| p.map(|x| x as f64))
            .collect();
        return Ok(vec![Subcell {
            domain: source.domain,
            rails: rails.to_vec(),
            geometry: RationalBezierMap::native_span(degrees, controls)
                .map_err(|_| "invalid native span map")?,
        }]);
    }
    let cuts = bounds.map(|interval| {
        let [lo, hi] = interval.map(rational);
        let width = (&hi - &lo) / num_bigint::BigInt::from(steps);
        (0..=steps)
            .map(|i| &lo + &width * num_bigint::BigInt::from(i))
            .collect::<Vec<_>>()
    });
    let mut result = Vec::new();
    for at in crate::exact::spline_tensor::coordinates([steps; 3]) {
        let domain = [0, 1, 2].map(|a| [cuts[a][at[a]].clone(), cuts[a][at[a] + 1].clone()]);
        let exact = restricted_controls(source, &domain)
            .map_err(|_| "exact analysis cell restriction failed")?;
        let controls = exact
            .into_iter()
            .map(|p| {
                let [x, y, z, w] =
                    p.map(|x| x.to_f64().ok_or("restricted analysis control out of range"));
                Ok([x?, y?, z?, w?])
            })
            .collect::<Result<Vec<_>>>()?;
        let geometry = RationalBezierMap::native_span(degrees, controls)
            .map_err(|_| "invalid restricted native span map")?;
        let [a, b, c] = domain.map(|v| Ok([stored(&v[0])?, stored(&v[1])?]) as Result<[Ratio; 2]>);
        let domain = [a?, b?, c?];
        // An orientation-preserving affine restriction preserves the parent
        // certificate and retains precisely the rails touched by this child.
        let rails = rails
            .iter()
            .copied()
            .filter(|r| {
                r.iter().all(|&(axis, upper)| {
                    domain[axis][usize::from(upper)] == source.domain[axis][usize::from(upper)]
                })
            })
            .collect();
        result.push(Subcell {
            domain,
            rails,
            geometry,
        });
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bracket::BracketBlock, nurbs_volume::NurbsVolume};

    #[test]
    fn restricts_a_certified_span_even_when_child_controls_exceed_persistent_capacity() {
        let controls = crate::exact::spline_tensor::coordinates([2; 3])
            .map(|at| {
                let w = (1_i64 << 62) + 1 + at[0] as i64;
                [at[0] as i64 * w, at[1] as i64 * w, at[2] as i64 * w, w]
            })
            .collect();
        let body = NurbsVolume::from_bezier(&BracketBlock {
            id: "weighted".into(),
            degrees: [1; 3],
            controls,
        })
        .unwrap();
        assert!(body.insert_knot(0, Ratio::new(1, 2).unwrap(), 1).is_err());
        let source = body.extract_bezier().unwrap().remove(0);
        let full = subcells(&source, source.domain, &[], 1).unwrap().remove(0);
        let children = subcells(&source, source.domain, &[], 2).unwrap();
        assert_eq!(children.len(), 8);
        let probe = [0.2, 0.4, 0.7];
        for (at, child) in crate::exact::spline_tensor::coordinates([2; 3]).zip(children) {
            let local = child.geometry.evaluate(probe).unwrap();
            let original = full
                .geometry
                .evaluate([0, 1, 2].map(|i| (at[i] as f64 + probe[i]) / 2.))
                .unwrap();
            for component in 0..3 {
                assert!((original.position[component] - local.position[component]).abs() < 1e-14);
                for axis in 0..3 {
                    assert!(
                        (original.jacobian_columns[axis][component] / 2.
                            - local.jacobian_columns[axis][component])
                            .abs()
                            < 1e-14
                    );
                }
            }
        }
    }
}

pub(super) fn factor(level: usize) -> Result<usize> {
    1usize
        .checked_shl(u32::try_from(level).map_err(|_| "h level exceeds supported range")?)
        .ok_or("h-refined cell count overflow")
}
