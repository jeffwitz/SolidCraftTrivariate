//! Compare whole legs in physical coordinates. The ideal Jacobian factors
//! as an orthogonal frame times diag(J_section, v); the perturbed one uses
//! the SAME right factor and a frame with bounded column perturbations.
use super::*;

// Euclidean norm from the component sum, on the whole section control box.
fn position(m: &Station, rect: &[[Q; 2]; 2]) -> Q {
    let mut norm = Q::zero();
    for x in &rect[0] {
        for y in &rect[1] {
            norm = norm.max(at(m, x, y).iter().map(Signed::abs).sum());
        }
    }
    norm
}

fn distortion(a: &Segment, b: &[Station], rect: &[[Q; 2]; 2]) -> Q {
    let low = b.iter().map(|m| &m[11]).min().unwrap();
    let delta: Vec<Station> = b
        .iter()
        .zip(&a.columns)
        .map(|(m, h)| from_fn(|k| &m[k] - &h[k]))
        .collect();
    let dw = delta.iter().map(|m| m[11].abs()).max().unwrap();
    // Each ideal transverse axis has norm one. Divide the homogeneous
    // error minus its weight error times the ideal unit axis by W_new.
    let axis = |j: usize| {
        let d = delta
            .iter()
            .map(|m| m[j..j + 3].iter().map(Signed::abs).sum::<Q>())
            .max()
            .unwrap();
        (d + &dw) / low
    };
    // W_new dX = dH - X dW. Differentiate, retaining the terms in X'
    // and W_new'. Hull bounds on first differences use the whole-leg clock.
    let x = a
        .columns
        .iter()
        .map(|m| position(m, rect) / &m[11])
        .max()
        .unwrap();
    let dx = bound(&a.columns, b, rect);
    let degree = n((b.len() - 1) as i64);
    let derivative = delta
        .windows(2)
        .zip(b.windows(2))
        .map(|(d, h)| {
            let diff = from_fn(|k| &d[1][k] - &d[0][k]);
            position(&diff, rect) + &x * diff[11].abs() + &dx * (&h[1][11] - &h[0][11]).abs()
        })
        .max()
        .unwrap();
    let axial = (degree * derivative + &a.speed[1] * dw.clone()) / low;
    axis(0) + axis(4) + axial / &a.speed[0]
}

pub(super) fn qualified(
    section: &RegularSection,
    exact: &[Segment],
    fitted: &[Vec<Station>],
    rect: &[[Q; 2]; 2],
) -> bool {
    let Some(sizes) = rigid::sizes(section) else {
        return false;
    };
    exact.iter().zip(fitted).all(|(leg, columns)| {
        if !columns.iter().all(|m| m[11].is_positive()) {
            return false;
        }
        let e = distortion(leg, columns, rect);
        // Singular values of the new frame are in [1-e, 1+e].
        let k = Q::from_integer(SHARED_MAX_KAPPA.into()) * (Q::one() - &e) / (Q::one() + &e);
        if k < Q::one() || section.planar_ratio_bound() > &(&k + k.recip()) {
            return false;
        }
        let (count, _) = rigid::partition(leg, Some(&sizes));
        let m = Q::from_integer(count.into());
        &sizes[0] * m.pow(2) <= (&k * &leg.speed[0]).pow(2)
            && &sizes[1] * leg.speed[1].pow(2) <= (k * m).pow(2)
    })
}
