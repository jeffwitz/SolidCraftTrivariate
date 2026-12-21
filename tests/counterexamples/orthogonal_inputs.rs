use super::*;

#[test]
fn refuse_misses_identity_and_unresolved_shapes() {
    use solidcraft_trivariate::exact::bezier::Q;
    for p in COPIES {
        let part = twin();
        let mut cases = Vec::new();
        let mut add = |edit: fn(&mut Part)| {
            let mut d = part.clone();
            edit(&mut d);
            cases.push(d);
        };
        add(|d| d.wells.clear());
        add(|d| d.wells[0][0] = 0);
        add(|d| d.wells[1][0] = 8);
        add(|d| d.side[1] = 12);
        add(|d| d.side[0] = 3);
        add(|d| d.side[2] = 0);
        add(|d| d.side[3] = 12);
        add(|d| d.depth = 5);
        add(|d| d.depth = 10);
        add(|d| d.depth = 20);
        add(|d| d.size[2] = 901);
        add(|d| {
            d.wells.truncate(1);
            d.side = [4, 6, 4, 8];
            d.depth = 6;
        });
        for bad in cases {
            assert!(bad.compile(p).is_err(), "{bad:?}");
        }
        let (base, req) = part.inputs(p);
        for modify in [0, 1, 2, 3, 4, 5] {
            let mut r = req.clone();
            match modify {
                0 => {
                    r.entry_face_identity = format!(
                        r#"["{}","lateral","{}"]"#,
                        part.id("extrude"),
                        part.id("stock-back")
                    )
                }
                1 => {
                    r.frame.origin =
                        std::array::from_fn(|i| &r.frame.origin[i] + &r.frame.normal[i])
                }
                2 => r.frame.x_axis[0] += Q::from_integer(3.into()),
                3 => r.contour = part.id("well-0"),
                4 => r.depth = Q::new(1.into(), 3.into()),
                _ => {
                    let Json::Array(v) = fields(&mut r.profile).get_mut("nurbs_entities").unwrap()
                    else {
                        unreachable!()
                    };
                    let Json::Array(controls) = fields(&mut v[0]).get_mut("controls").unwrap()
                    else {
                        unreachable!()
                    };
                    let Json::Array(pt) = &mut controls[0] else {
                        unreachable!()
                    };
                    pt[1] = Json::Number("3".into());
                }
            }
            assert!(NativeFeature::compile_orthogonal_crossing(
                "untouched".into(),
                base.clone(),
                r
            )
            .is_err());
        }
    }
}
