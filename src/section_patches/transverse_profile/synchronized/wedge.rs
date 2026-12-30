//! Local chart where the lateral floor cuts through the far wall of a bore.
use super::*;
use crate::exact::tensor_jacobian::TensorBernstein as B;
pub(super) type Tips = std::collections::BTreeMap<String, bool>;

pub(super) fn gap(
    out: &mut Vec<NurbsVolume>,
    s: &Strip,
    z: [&Vec<Q>; 2],
    d: [&Vec<Q>; 2],
    tips: &mut Tips,
) -> Result<()> {
    let last = s.x.len() - 1;
    let (a, b) = (d[0], d[1]);
    if a.iter()
        .zip(b)
        .enumerate()
        .any(|(i, (lo, hi))| hi < lo || (hi == lo && i != 0 && i != last))
    {
        return Err("crossing_floor_order");
    }
    let i = 3 * usize::from(a[0] == b[0]);
    let j = last - 3 * usize::from(a[last] == b[last]);
    if i > j {
        return Err("crossing_unresolved_lens");
    }
    if i < j {
        slab(out, s, i, j, z, d)?;
    }
    for (enabled, start, right) in [(i > 0, 0, false), (j < last, j, true)] {
        if enabled {
            tip(out, s, start, right, z, d)?;
            let p = out.last().unwrap();
            p.extract_bezier().map_err(|_| "crossing_tip_extract")?[0].map_class()?;
            tips.insert(p.id.clone(), right);
        }
    }
    Ok(())
}

// s=u+v-uv and r=v(1-u/2) map the square onto 0<=r<=s<=1.
// det(d(s,r)/d(u,v))=1-(u+v)/2. The opposite chord is split in two.
// With G(s)=wall(s)-floor and G(0)=0, depth=floor+r G(s)/s is
// polynomial. The two sides use the *same* s for both height graphs.
fn tip(
    out: &mut Vec<NurbsVolume>,
    row: &Strip,
    start: usize,
    right: bool,
    mut z: [&Vec<Q>; 2],
    d: [&Vec<Q>; 2],
) -> Result<()> {
    let at = |i: usize| start + if right { 3 - i } else { i };
    if !right {
        z.reverse();
    }
    let one = Q::one();
    let zero = Q::zero();
    let bi = |v: Vec<Q>| B::new([1, 1, 0], v);
    let s = bi(vec![zero.clone(), one.clone(), one.clone(), one.clone()])?;
    let c = bi(vec![one.clone(), zero.clone(), zero.clone(), zero.clone()])?;
    let r = bi(vec![
        zero.clone(),
        one.clone(),
        zero.clone(),
        Q::new(1.into(), 2.into()),
    ])?;
    let (cube, radial) = triangle_basis(s, c, r)?;
    let weight = |i: usize| Q::from_integer([1, 3, 3, 1][i].into());
    let floor = &d[0][at(0)];
    let mut net = vec![];
    for k in 0..16 {
        let eval = |curve: &[Q]| {
            (0..4)
                .map(|i| &curve[at(i)] * &cube[i].values[k] * weight(i))
                .sum::<Q>()
        };
        let depth = floor
            + (1..4)
                .map(|i| (&d[1][at(i)] - floor) * &radial[i - 1].values[k] * weight(i))
                .sum::<Q>();
        for h in z {
            net.push([eval(&row.x), eval(h), depth.clone(), Q::one()]);
        }
    }
    parent(out, [3, 3, 1], net)
}

// Compose a cubic rail with s and its width divided by s with r.
// The caller supplies the triangle chart and c=1-s.
pub(super) fn triangle_basis(s: B, c: B, r: B) -> Result<([B; 4], Vec<B>)> {
    let cs = c.product(&s)?;
    let squares = [c.product(&c)?, cs, s.product(&s)?];
    let cube = [
        squares[0].product(&c)?,
        squares[0].product(&s)?,
        squares[1].product(&s)?,
        squares[2].product(&s)?,
    ];
    let radial = squares
        .iter()
        .map(|v| v.product(&r))
        .collect::<Result<Vec<_>>>()?;
    Ok((cube, radial))
}
