#[allow(dead_code)]
#[path = "../examples/lateral_spline_cut_probe.rs"]
mod captured;

use num_traits::{One, Zero};
use solidcraft_trivariate::{
    exact::{
        bezier::{evaluate_tensor, Q},
        ruled_plane::split_ruled_span,
    },
    nurbs_body::NurbsBody,
};

fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}

#[test]
fn floor_plane_splits_the_two_edited_stock_sectors_exactly() {
    let model = captured::prepared_fixture();
    let body = NurbsBody::from_json(model.field("body").unwrap()).unwrap();
    let mut seams = Vec::new();
    let mut patches = Vec::new();
    for sector in [3, 4] {
        let p = &body
            .parents
            .iter()
            .find(|p| p.id.ends_with(&format!("cap0:cut-sector-{sector}")))
            .unwrap();
        let mut spans = p.extract_bezier().unwrap();
        let src = spans.pop().unwrap().block;
        let split = split_ruled_span(&src, 1, &[q(1), q(0), q(0), q(-39)]).unwrap();
        let shape = split.degrees().map(|x| x + 1);
        let mut seam = Vec::new();
        for i in 0..shape[0] {
            for k in 0..shape[2] {
                let cut = &split.controls(false)[(i * 2 + 1) * shape[2] + k];
                assert_eq!(cut, &split.controls(true)[(i * 2) * shape[2] + k]);
                assert_eq!(cut[0], &cut[3] * q(39));
                if i == if sector == 3 { shape[0] - 1 } else { 0 } {
                    seam.push(std::array::from_fn::<_, 3, _>(|j| &cut[j] / &cut[3]));
                }
            }
        }
        seams.push(seam);
        let source: Vec<_> = src.controls.iter().map(|p| p.map(q)).collect();
        let ratio = Q::new(1.into(), 3.into());
        let val = |v: Q| {
            evaluate_tensor(src.degrees, &source, &[ratio.clone(), v, ratio.clone()])
                .unwrap()
                .0
        };
        let h0 = val(Q::zero());
        let h1 = val(Q::one());
        let d0 = &h0[0] - &h0[3] * q(39);
        let d1 = &h1[0] - &h1[3] * q(39);
        let cut = &d0 / (&d0 - d1);
        for (net, radial) in [
            (split.controls(false), &cut * &ratio),
            (split.controls(true), &cut + (Q::one() - &cut) * &ratio),
        ] {
            let actual = evaluate_tensor(
                split.degrees(),
                net,
                &[ratio.clone(), ratio.clone(), ratio.clone()],
            )
            .unwrap()
            .0;
            let expected = val(radial);
            for j in 0..3 {
                assert_eq!(&actual[j] * &expected[3], &expected[j] * &actual[3]);
            }
        }
        for upper in [false, true] {
            assert_eq!(
                split.stored_patch(upper).unwrap_err(),
                "rational homogeneous net exceeds i64"
            );
        }
        // At x=28 at least one ruling falls short in each affected sector.
        assert!(split_ruled_span(&src, 1, &[q(1), q(0), q(0), q(-28)]).is_err());
        patches.push(split);
    }
    let mut bounds = [
        [q(39), q(40)],
        [q(2), q(39)],
        [q(2), Q::new(19.into(), 2.into())],
    ];
    solidcraft_trivariate::exact::ruled_strip::covers_box(&patches, [0, 1, 2], [0, 1, 2], &bounds)
        .unwrap();
    // Enclose the quantized cubic spans (and closing segment) rather than
    // using the sketch fit points, which do not bound a spline.
    for span in captured::side_profile_spans() {
        let qpt = |v: f64| Q::new(((v * 1e9).round() as i64).into(), 1000000000_i64.into());
        let mut spans = vec![span.into_iter().map(|p| p.map(qpt)).collect::<Vec<_>>()];
        for _ in 0..4 {
            spans = spans
                .into_iter()
                .flat_map(|c| {
                    let (l, r) = solidcraft_trivariate::exact::bezier::split(
                        &c,
                        &Q::new(1.into(), 2.into()),
                    );
                    [l, r]
                })
                .collect();
        }
        for h in spans.iter().flatten() {
            for j in 0..2 {
                assert!(&h[j] > &(&bounds[j + 1][0] * &h[2]));
                assert!(&h[j] < &(&bounds[j + 1][1] * &h[2]));
            }
        }
    }
    let rect = solidcraft_trivariate::exact::ruled_strip::rectify_box(
        &patches,
        [0, 1, 2],
        [0, 1, 2],
        &bounds,
    )
    .unwrap();
    assert_eq!(rect.len(), 2);
    for j in 0..2 {
        for k in 0..2 {
            assert_eq!(rect[0][4 * j + 2 + k], rect[1][4 * j + k]);
        }
    }
    for (j, expected) in [
        Q::new(198512541209_i64.into(), 12000000000_i64.into()),
        Q::new(16047678252_i64.into(), 1000000000_i64.into()),
    ]
    .into_iter()
    .enumerate()
    {
        let h = rect[0][4 * j + 2];
        assert_eq!(Q::new(h[1].into(), h[3].into()), expected);
    }
    bounds[1][1] = q(40);
    assert!(solidcraft_trivariate::exact::ruled_strip::covers_box(
        &patches,
        [0, 1, 2],
        [0, 1, 2],
        &bounds
    )
    .is_err());
    assert_eq!(seams[0], seams[1]);
}

#[test]
fn turned_scaled_strip_preserves_its_normal_plane_and_positive_orientation() {
    use solidcraft_trivariate::{bracket::BracketBlock, exact::ruled_strip::rectify_box};
    let world = [2, 1, 0];
    let axes = [2, 0, 1];
    let block = BracketBlock {
        id: "turned".into(),
        degrees: [1, 1, 1],
        controls: (0..8)
            .map(|id| {
                let radial = id / 4;
                let axial = id / 2 % 2;
                let across = id % 2;
                [2 + 8 * axial, 4 + 12 * across, 12 - 8 * radial, 1]
            })
            .collect(),
    };
    let patch = split_ruled_span(&block, 0, &[q(0), q(0), q(1), q(-8)]).unwrap();
    for inside in [false, true] {
        assert_eq!(patch.stored_patch(inside).unwrap().0, [1, 1, 1]);
    }
    let rect = rectify_box(
        &[patch],
        axes,
        world,
        &[[q(8), q(12)], [q(5), q(15)], [q(3), q(9)]],
    )
    .unwrap();
    assert_eq!(rect[0][0], [3, 15, 8, 1]);
    assert_eq!(rect[0][7], [9, 5, 12, 1]);
    assert!(split_ruled_span(&block, 0, &[q(0), q(0), q(1), q(-12)]).is_err());
}
