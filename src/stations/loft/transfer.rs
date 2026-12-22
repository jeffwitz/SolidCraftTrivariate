//! Transport a general L1 atlas by diagonal affine changes. Compare all
//! homogeneous controls, not just vertices or a fitted transformation.
use super::*;
use crate::{
    curved_skeleton::{self, Sketch},
    section_patches::regular_section,
};

struct Change {
    scale: Point,
    shift: Point,
}
fn affine(a: &Sketch, b: &Sketch) -> Result<Change> {
    let loops = |s: &Sketch| s.operations.len();
    if loops(a) != loops(b)
        || a.base_operation_id != b.base_operation_id
        || a.operations.iter().zip(&b.operations).any(|(x, y)| {
            x.operation_id != y.operation_id || y.add || !y.z[0].is_zero() || y.z[1] != b.height
        })
    {
        return Err("incompatible loft operations".into());
    }
    let bounds = |s: &Sketch, k: usize| {
        let values = s
            .outer
            .spans
            .iter()
            .flat_map(|x| &x.controls)
            .map(|p| &p[k] / &p[2]);
        (values.clone().min().unwrap(), values.max().unwrap())
    };
    let mut m = Change {
        scale: from_fn(|_| Q::zero()),
        shift: from_fn(|_| Q::zero()),
    };
    for k in 0..2 {
        let ((u, v), (x, y)) = (bounds(a, k), bounds(b, k));
        if u >= v || x >= y {
            return Err("flat loft profile".into());
        }
        m.scale[k] = (y - &x) / (v - &u);
        m.shift[k] = x - u * &m.scale[k];
    }
    let pairs = std::iter::once((&a.outer, &b.outer)).chain(
        a.operations
            .iter()
            .zip(&b.operations)
            .map(|(x, y)| (&x.contour, &y.contour)),
    );
    for (p, q) in pairs {
        if p.recipe_id != q.recipe_id || p.spans.len() != q.spans.len() {
            return Err("loft correspondence not proved".into());
        }
        for (u, v) in p.spans.iter().zip(&q.spans) {
            if u.entity_id != v.entity_id
                || u.controls.len() != v.controls.len()
                || u.controls.iter().zip(&v.controls).any(|(x, y)| {
                    x[2] != y[2]
                        || (0..2).any(|k| &x[k] * &m.scale[k] + &x[2] * &m.shift[k] != y[k])
                })
            {
                return Err("loft requires common affine motion or compatible collars".into());
            }
        }
    }
    Ok(m)
}

pub(super) fn lift(f: &Frame, levels: &[Level], clock: &[Ratio]) -> Result<Option<Solid>> {
    if levels.iter().any(|l| l.shift != 0) {
        return Ok(None);
    }
    let a = curved_skeleton::parse_section(&levels[0].section)?;
    let Ok(maps) = levels
        .iter()
        .map(|l| affine(&a, &curved_skeleton::parse_section(&l.section)?))
        .collect::<Result<Vec<_>>>()
    else {
        return Ok(None);
    };
    let section = regular_section(&levels[0].section)?;
    let mut body = section.unit_prism().clone();
    let mut quality = Quality::Certified;
    for p in &mut body.parents {
        if p.controls.len() / 2 > spline::MAX_CONTROLS / levels.len() {
            return Err("loft control budget".into());
        }
        let mut net = vec![];
        for pair in p.controls.chunks_exact(2) {
            let h = pair[0].map(n);
            for (m, l) in maps.iter().zip(levels) {
                let mut v = from_fn(|_| h[3].clone());
                for (i, u) in v[..3].iter_mut().enumerate() {
                    *u = (&f.origin[i] + &f.axes[2][i] * &l.height) * &h[3];
                    for k in 0..2 {
                        *u += &f.axes[k][i] * (&h[k] * &m.scale[k] + &h[3] * &m.shift[k]);
                    }
                }
                net.push(v);
            }
        }
        p.controls = encode_homogeneous_q(&net)?;
        p.shape[2] = levels.len();
        p.knots[2] = [&[Ratio::zero()][..], clock, &[Ratio::one()]].concat();
        certify(p, &mut quality)?;
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok(Some(Solid {
        matrix_error_mm: Q::zero(),
        body,
        segment_knots: clock.to_vec(),
        quality,
    }))
}
