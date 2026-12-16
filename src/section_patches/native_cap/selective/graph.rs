//! An offset trimmed by two parallel walls. Write the picked quadratic
//! graph as y=f(x) in a rational orthonormal frame. Keep x unchanged so
//! no point leaves either wall. The error concerns the graph of the ideal
//! normal offset at the same x, including its continuation up to the walls.
use super::*;
use crate::exact::polynomial as poly;
use crate::section_patches::geometry::affine;

const WALL: &str = "partial_cap_curve_requires_radial_end";
const ERROR: &str = "partial_cap_graph_offset_unproven";

/// x = u - d f'(u)/sqrt(1+f'(u)^2) has a unique inverse for d M < 1.
/// With g(x,d) the height there, g_d = sqrt(1+f'(u)^2). Therefore
/// |g_dd| <= M S_ext² / ((1+S_ext²)(1-d M)), where |u-x|<=d.
/// Taylor's theorem for sqrt(1+z) gives the other term, 5 z^4/128.
/// Divide the total bound by d and test at the maximum offset.
fn certify(width: &Q, eps: &Q, slope: Q, m: Q) -> Result<()> {
    let bend = width * &m;
    if bend >= Q::one() {
        return Err(ERROR);
    }
    let ext = (&slope + &bend).pow(2);
    let drift = &bend * &ext / (q(2) * (Q::one() + ext) * (Q::one() - &bend));
    if drift + q(5) * slope.pow(8) / q(128) > *eps {
        return Err(ERROR);
    }
    Ok(())
}

struct Graph {
    x: P,
    y: P,
    // f(x)=c + bx + k x²/2. All pieces must be the same polynomial.
    law: Option<[Q; 3]>,
    max_slope: Q,
}

impl Graph {
    fn span(&mut self, piece: &Piece) -> Result<Vec<P>> {
        let Kind::Curve { controls, .. } = &piece.kind else {
            return Err(WALL);
        };
        if !controls.iter().all(|h| h[2] == controls[0][2])
            || !dot(&self.y, &direction(piece, &piece.a)?).is_positive()
        {
            return Err(WALL);
        }
        let coord = |axis: &P| {
            poly::bernstein_to_power(
                &controls
                    .iter()
                    .map(|h| dot(&affine(h), axis))
                    .collect::<Vec<_>>(),
            )
        };
        let x = coord(&self.x);
        let y = coord(&self.y);
        if poly::degree(&x) != 1 || poly::degree(&y) != 2 {
            return Err(WALL);
        }
        let slope = poly::scale(&poly::derivative(&y), &(Q::one() / &x[1]));
        let k = &slope[1] / &x[1];
        let b = &slope[0] - &k * &x[0];
        let c = &y[0] - &x[0] * (&b + &x[0] * &k / q(2));
        let law = [c, b, k];
        if self.law.as_ref().is_some_and(|previous| previous != &law) {
            return Err(WALL);
        }
        self.law = Some(law);
        self.max_slope = self
            .max_slope
            .clone()
            .max(slope[0].abs())
            .max((&slope[0] + &slope[1]).abs());

        let z = poly::mul(&slope, &slope);
        let mut f = vec![Q::one() / q(16)];
        for v in [-Q::one() / q(8), Q::one() / q(2), Q::one()] {
            f = poly::add(&vec![v], &poly::mul(&z, &f));
        }
        Ok(poly::power_to_bernstein(&f, poly::degree(&f))?
            .iter()
            .map(|w| [&self.y[0] * w, &self.y[1] * w])
            .collect())
    }
}

pub(super) fn fit(
    pieces: &[Piece],
    ends: &BTreeMap<P, Vec<End<'_>>>,
    ids: &[String],
    width: &Q,
    eps: &Q,
) -> Result<Motion> {
    let mut walls = Vec::new();
    for (p, sides) in ends {
        let &[a, b] = sides.as_slice() else {
            return Err("partial_cap_not_closed");
        };
        if a.0 == b.0 {
            continue;
        }
        let (active, stop) = if a.0 { (a.1, b.1) } else { (b.1, a.1) };
        let Kind::Line(n) = &stop.kind else {
            return Err(WALL);
        };
        walls.push((n, direction(active, p)?));
    }
    let [(x, inward), (other, _)] = walls.as_slice() else {
        return Err(WALL);
    };
    if dot(x, other) != -Q::one() {
        return Err(WALL);
    }
    let mut y = [-x[1].clone(), x[0].clone()];
    if dot(&y, inward).is_negative() {
        y = y.map(|v| -v);
    }
    let mut graph = Graph {
        x: (*x).clone(),
        y,
        law: None,
        max_slope: Q::zero(),
    };
    let mut out = Motion::default();
    for piece in pieces
        .iter()
        .filter(|s| s.entity.as_ref().is_some_and(|id| ids.contains(id)))
    {
        let d = graph.span(piece)?;
        for (p, v) in [(&piece.a, &d[0]), (&piece.b, d.last().ok_or(WALL)?)] {
            if out
                .nodes
                .insert(p.clone(), v.clone())
                .is_some_and(|old| &old != v)
            {
                return Err(WALL);
            }
        }
        out.graph.insert(
            (
                piece.parent.clone(),
                piece.axis,
                piece.upper,
                piece.range.clone(),
            ),
            d,
        );
    }
    certify(width, eps, graph.max_slope, graph.law.ok_or(WALL)?[2].abs())?;
    Ok(out)
}
