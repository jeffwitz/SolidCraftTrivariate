//! An exact change of coordinates for a prismatic body. Parent parameters
//! and named regions are never inferred from the transformed geometry.
use super::*;
use crate::exact::vector::dot3_q;

type Vector = [Q; 3];
struct Rotation([Vector; 3]);

impl Rotation {
    fn from_height(body: &WideNurbsBody) -> Result<Option<Self>> {
        let p = body.parents.first().ok_or("empty body")?;
        let [a, b, ..] = p.controls.as_slice() else {
            return Err("missing height controls");
        };
        let delta: Vector = std::array::from_fn(|j| q(b[j]) * q(a[3]) - q(a[j]) * q(b[3]));
        if delta.iter().filter(|x| !x.is_zero()).count() <= 1 {
            return Ok(None);
        }
        let length = rational_sqrt(&dot3_q(&delta, &delta)).ok_or("irrational height direction")?;
        // Householder reflection taking the height unit vector to +Z.
        // Reverse X as well, so the resulting frame is right handed.
        let mut v = delta;
        v[2] -= length;
        let vv = dot3_q(&v, &v);
        require(vv.is_positive(), "invalid extrusion frame")?;
        let rows = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let value = q(i128::from(i == j)) - q(2) * &v[i] * &v[j] / &vv;
                if i == 0 {
                    -value
                } else {
                    value
                }
            })
        });
        Ok(Some(Self(rows)))
    }

    fn inverse(&self) -> Self {
        Self(std::array::from_fn(|i| {
            std::array::from_fn(|j| self.0[j][i].clone())
        }))
    }

    fn apply(&self, x: &Vector) -> Vector {
        self.0.each_ref().map(|row| dot3_q(row, x))
    }

    fn ratios(&self, v: [Ratio; 3]) -> Result<[Ratio; 3]> {
        let [x, y, z] = self
            .apply(&v.map(rational))
            .map(|x| stored_ratio(x).map_err(|_| "rotated radius law overflow"));
        Ok([x?, y?, z?])
    }

    fn parent(&self, p: &Parent) -> Result<Parent> {
        let controls = p
            .controls
            .iter()
            .map(|&[x, y, z, w]| {
                let [a, b, c] = self.apply(&[q(x), q(y), q(z)]);
                [a, b, c, q(w)]
            })
            .collect::<Vec<_>>();
        Parent::from_exact(p.id.clone(), p.degrees, p.knots.clone(), p.shape, &controls)
            .map_err(|_| "rotated parent storage overflow")
    }
}

/// Rotate both the sharp input and the design law. The axis-aligned
/// contract still verifies every row, level and contact independently.
pub(super) fn oriented(
    body: &WideNurbsBody,
    law: FloorRadius,
    edit: impl FnOnce(&WideNurbsBody, FloorRadius) -> Result<WideNurbsBody>,
) -> Result<WideNurbsBody> {
    let Some(frame) = Rotation::from_height(body)? else {
        return edit(body, law);
    };
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let mut local = body.clone();
    for p in &mut local.parents {
        *p = frame.parent(p)?;
    }
    let law = FloorRadius {
        origin: frame.ratios(law.origin)?,
        gradient: frame.ratios(law.gradient)?,
        ..law
    };
    let mut out = edit(&local, law)?;
    let back = frame.inverse();
    let mut original = BTreeMap::new();
    for (p, start) in local.parents.iter().zip(&body.parents) {
        original.insert(p.id.as_str(), (p, start));
    }
    for p in &mut out.parents {
        *p = match original.get(p.id.as_str()) {
            Some(&(local, start)) if p == local => start.clone(),
            _ => back.parent(p)?,
        };
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    jacobian3::certify_vertex_spans(&out)?;
    Ok(out)
}
