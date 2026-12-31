//! A rectangle less one quarter of a disk, extruded a positive height.
//! Its lower edge and the circle centred at (0,r) leave the origin
//! with the same tangent. Use only the six named sides of the stock.
//! The complete control net below is an independent analytic input.
use solidcraft_trivariate::{constraint_system::Ratio, json::parse, nurbs_body::WideNurbsBody};

pub fn wedge(length: i128, r: i128, h: i128) -> WideNurbsBody {
    let mut body =
        WideNurbsBody::from_json(&parse(include_str!("trihedral_saddles.json")).unwrap()).unwrap();
    let p = &mut body.parents[0];
    p.shape = [3, 3, 2];
    p.degrees = [2, 2, 1];
    let quad = vec![
        Ratio::zero(),
        Ratio::zero(),
        Ratio::zero(),
        Ratio::one(),
        Ratio::one(),
        Ratio::one(),
    ];
    p.knots[0] = quad.clone();
    p.knots[1] = quad;
    p.controls.clear();
    // Increasing v runs towards the tip. At v=1 the arc has
    // x=2ru/(1+u²), y=2ru²/(1+u²). The inner pole keeps the
    // transverse derivative nonzero everywhere else on u=0.
    for [x, y, w] in [
        [16 * length, 0, 16],
        [8 * length, 0, 16],
        [0, 0, 16],
        [24 * length, 8 * r, 24],
        [12 * length + 8 * r, 5 * r, 20],
        [16 * r, 0, 16],
        [32 * length, 32 * r, 32],
        [16 * (length + r), 32 * r, 32],
        [32 * r, 32 * r, 32],
    ] {
        p.controls.extend([[x, y, 0, w], [x, y, h * w, w]]);
    }
    body.validate_structure().unwrap();
    body
}
