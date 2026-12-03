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
    let p = treatment_parent(
        &b,
        &side(2, true),
        &side(1, false),
        &offset,
        &scalar(1, 4),
        true,
    )
    .unwrap();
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
    let full = treatment_parent(
        &b,
        &side(2, true),
        &side(1, false),
        &full_contact,
        &scalar(2, 1),
        true,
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
    assert!(treatment_parent(
        &b,
        &side(2, true),
        &side(1, false),
        &offset,
        &scalar(3, 1),
        true
    )
    .is_err());
}

#[test]
fn chamfer_meridian_is_the_exact_segment_between_the_contacts() {
    let controls = [0, 1]
        .into_iter()
        .flat_map(|x| {
            [0, 4]
                .into_iter()
                .flat_map(move |y| [0, 4].map(|z| [x, y, z, 1]))
        })
        .collect();
    let source = BracketBlock {
        id: "sector".into(),
        degrees: [1, 1, 1],
        controls,
    };
    let side = |axis, upper| BlockSide {
        block: source.id.clone(),
        axis,
        upper,
    };
    for upper in [false, true] {
        let cap_z = if upper { 4 } else { 0 };
        let offset = [0, 1]
            .map(|s| [scalar(s, 1), scalar(1, 1), scalar(cap_z, 1), scalar(1, 1)])
            .to_vec();
        let body = treatment_parent(
            &source,
            &side(2, upper),
            &side(1, false),
            &offset,
            &scalar(1, 1),
            false,
        )
        .unwrap();
        for s in 0..=body.degrees[0] {
            let at = |i: usize| {
                body.controls[tensor::index(body.shape, [s, 0, if upper { 2 + i } else { 2 - i }])]
            };
            let (wall, middle, cap) = (at(0), at(1), at(2));
            assert_eq!(wall[3], cap[3]);
            assert_eq!(wall[1], 0);
            assert_eq!(cap[1], cap[3]);
            assert_eq!(cap[2], cap_z * cap[3]);
            assert_eq!(
                wall[2],
                (if upper { cap_z - 1 } else { cap_z + 1 }) * wall[3]
            );
            for i in 0..4 {
                assert_eq!(2 * middle[i], wall[i] + cap[i]);
            }
        }
        for cell in body.extract_bezier().unwrap() {
            assert_eq!(
                certify_geometric_orientation(cell.block.degrees, &cell.block.controls).orientation,
                InteriorOrientation::Positive
            );
        }
    }
}
