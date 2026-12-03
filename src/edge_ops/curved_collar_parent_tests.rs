use super::*;
use crate::geometric_orientation_certificate::{
    certify_geometric_orientation, InteriorOrientation,
};

fn scalar(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

#[test]
fn existing_rational_outer_wall_and_base_survive_the_inner_fillet() {
    // The upper face of the original map is stationary in z. Its outer
    // wall has an axial rational law distinct from the new inner wall.
    let mut controls = Vec::new();
    for x in 0..=1 {
        for y in [0, 4] {
            for (zw, w) in [(0, 1), (2, 1), (4, 2)] {
                controls.push([x * w, y * w, zw, w]);
            }
        }
    }
    let b = BracketBlock {
        id: "sector".into(),
        degrees: [1, 1, 2],
        controls,
    };
    let side = |axis, upper| BlockSide {
        block: b.id.clone(),
        axis,
        upper,
    };
    let original = NurbsVolume::from_bezier(&b).unwrap();
    let offset = [0, 1]
        .map(|x| [scalar(x, 1), scalar(1, 4), scalar(2, 1), scalar(1, 1)])
        .to_vec();
    let p = fillet_parent(&b, &side(2, true), &side(1, false), &offset, &scalar(1, 4)).unwrap();
    assert_eq!(p.id, original.id);
    for cell in p.extract_bezier().unwrap() {
        let cert = certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
        assert_eq!(cert.orientation, InteriorOrientation::Positive);
    }
    for i in 0..=4 {
        for j in 0..=4 {
            let at = |x, y, z| [x, y, z].map(|n| Ratio::new(n, 4).unwrap());
            for uvw in [at(i, 4, j), at(i, j, 0)] {
                assert_eq!(
                    original.evaluate(uvw).unwrap().point,
                    p.evaluate(uvw).unwrap().point
                );
            }
            let t = Ratio::new(4 + j, 8).unwrap();
            let xyz = p
                .evaluate([Ratio::new(i, 4).unwrap(), Ratio::new(0, 1).unwrap(), t])
                .unwrap()
                .point;
            let dy = &xyz[1] - scalar(1, 4);
            let dz = &xyz[2] - scalar(7, 4);
            assert_eq!(&dy * &dy + &dz * &dz, scalar(1, 16));
        }
    }
    let full_contact = [0, 1]
        .map(|x| [scalar(x, 1), scalar(2, 1), scalar(2, 1), scalar(1, 1)])
        .to_vec();
    let full = fillet_parent(
        &b,
        &side(2, true),
        &side(1, false),
        &full_contact,
        &scalar(2, 1),
    )
    .unwrap();
    assert_eq!(full.knots[2], original.knots[2]);
    let cells = full.extract_bezier().unwrap();
    assert_eq!(cells.len(), 1);
    let cell = &cells[0].block;
    assert_eq!(
        certify_geometric_orientation(cell.degrees, &cell.controls).orientation,
        InteriorOrientation::Positive
    );
    for t in 0..=4 {
        let p = full
            .evaluate([Ratio::zero(), Ratio::zero(), Ratio::new(t, 4).unwrap()])
            .unwrap()
            .point;
        let y = &p[1] - scalar(2, 1);
        assert_eq!(&y * &y + &p[2] * &p[2], scalar(4, 1));
    }
    assert!(fillet_parent(&b, &side(2, true), &side(1, false), &offset, &scalar(3, 1)).is_err());
}
