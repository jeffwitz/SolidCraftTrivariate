use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    bracket::BezierBlock,
    constraint_system::Ratio,
    json::parse,
    nurbs_body::codec::{parent_json, parse_parent, parse_tensor_parent},
    nurbs_volume::{NurbsVolumeError, WideNurbsVolume},
};

fn brick(base: [i128; 3], step: [i128; 3]) -> WideNurbsVolume {
    let controls = (0..8)
        .map(|index| {
            let [x, y, z] =
                std::array::from_fn(|a| base[a] + if index & (4 >> a) == 0 { 0 } else { step[a] });
            [x, y, z, 1]
        })
        .collect();
    WideNurbsVolume::from_bezier(&BezierBlock {
        id: "brick".into(),
        degrees: [1; 3],
        controls,
    })
    .unwrap()
}

#[test]
fn signed_permutations_preserve_affine_maps_across_widths() {
    let half = Ratio::new(1, 2).unwrap();
    let mut seed = 18721u32;
    for n in 0..60 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let offset = (1i128 << (64 + n % 44)) + i128::from(seed);
        let scale = 1i128 << (n % 8);
        let mut lengths = [3, 5, 7].map(|s| s * scale);
        lengths.rotate_left(n % 3);
        let sign = if n % 2 == 0 { 1 } else { -1 };
        let base = [-offset, offset / 2, offset + scale];
        let step = [sign * lengths[0], sign * lengths[1], lengths[2]];
        let p = brick(base, step);
        let encoded = parent_json(&p).to_string();
        let data = parse(&encoded).unwrap();
        let restored: WideNurbsVolume = parse_tensor_parent(&data).unwrap();
        assert_eq!(restored, p);
        assert!(parse_parent(&data).is_err());
        let axis = n % 3;
        let refined = restored.insert_knot(axis, half, 1).unwrap();
        assert_eq!(refined.extract_bezier().unwrap().len(), 2);
        let coarse = refined.remove_knot(axis, half, 0).unwrap();
        assert_eq!(coarse, p);
        let raised = coarse.elevate_degree(axis, 2).unwrap();
        for v in [refined, raised] {
            let at = v.evaluate([half; 3]).unwrap();
            for a in 0..3 {
                assert_eq!(
                    at.point[a],
                    Q::new((2 * base[a] + step[a]).into(), 2.into())
                );
                for b in 0..3 {
                    let slope = if a == b { step[a] } else { 0 };
                    assert_eq!(at.derivatives[a][b], Q::from_integer(slope.into()));
                }
            }
        }
    }
}

#[test]
fn no_rounding_or_wrap_on_input_or_refinement() {
    let p = brick([i128::MIN, 0, 0], [1; 3]);
    let raw = parent_json(&p).to_string();
    let large = raw.replace(&i128::MIN.to_string(), &format!("{}0", i128::MIN));
    assert!(parse_tensor_parent::<i128>(&parse(&large).unwrap()).is_err());
    let restored: WideNurbsVolume = parse_tensor_parent(&parse(&raw).unwrap()).unwrap();
    assert_eq!(restored, p);
    assert_eq!(
        restored.insert_knot(0, Ratio::new(1, 2).unwrap(), 1),
        Err(NurbsVolumeError::CoefficientOverflow)
    );
    assert_eq!(parent_json(&restored).to_string(), raw);
    let mut invalid = restored;
    invalid.controls[0][3] = 0;
    assert!(parse_tensor_parent::<i128>(&parent_json(&invalid)).is_err());
}

#[test]
fn integer_tokens_are_independent_of_the_selected_width() {
    use num_bigint::BigInt;
    let v = brick([i128::MIN, 0, 0], [1; 3]);
    let offset = -(BigInt::from(1u8) << 374usize);
    let raw = parent_json(&v)
        .to_string()
        .replace(&i128::MIN.to_string(), &offset.to_string());
    let data = parse(&raw).unwrap();
    let p = parse_tensor_parent::<BigInt>(&data).unwrap();
    assert_eq!(p.controls[0][0], offset);
    assert_eq!(parent_json(&p), data);
    assert!(parse_tensor_parent::<i128>(&data).is_err());
    let half = Ratio::new(1, 2).unwrap();
    let refined = p.insert_knot(0, half, 1).unwrap();
    assert_eq!(refined.extract_bezier().unwrap().len(), 2);
    assert_eq!(refined.remove_knot(0, half, 0).unwrap(), p);
}
