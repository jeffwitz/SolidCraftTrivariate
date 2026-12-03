use super::*;
use solidcraft_trivariate::{incidence::Orientation, nurbs_interface::VolumeInterface};

fn assert_stored_chamfer_planes(view: &Json) {
    // All stored Bernstein controls of both visible treatments must lie on
    // their respective supporting planes, including spans at the intersection.
    let mut matched = [0; 2];
    for face in view.field("design_faces").unwrap().items().unwrap() {
        let id = face
            .field("lineage")
            .unwrap()
            .field("operation_id")
            .unwrap()
            .text()
            .unwrap();
        let kind = match id {
            "edge-treatment-4" => 0,
            "edge-treatment-5" => 1,
            _ => continue,
        };
        let block = view
            .field("blocks")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .find(|b| b.field("id").unwrap() == face.field("block").unwrap())
            .unwrap();
        let shape: Vec<usize> = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|v| v.number::<usize>().unwrap() + 1)
            .collect();
        let side = face.field("side").unwrap().text().unwrap().as_bytes();
        let axis = b"uvw".iter().position(|a| a == &side[0]).unwrap();
        let fixed = if side[1] == b'1' { shape[axis] - 1 } else { 0 };
        let stride = shape[axis + 1..].iter().product::<usize>();
        for (i, p) in block
            .field("controls")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .enumerate()
        {
            if (i / stride) % shape[axis] != fixed {
                continue;
            }
            let [x, y, z, w] = <[i128; 4]>::try_from(
                p.items()
                    .unwrap()
                    .iter()
                    .map(|n| n.number::<i128>().unwrap())
                    .collect::<Vec<_>>(),
            )
            .unwrap();
            if kind == 0 {
                assert_eq!(4 * (y + z), w);
            } else {
                assert_eq!(40 * w - x + z, w);
            }
            assert!(
                4 * (y + z) >= w && 40 * w - x + z >= w,
                "uncut continuation crossed the adjacent chamfer"
            );
            matched[kind] += 1;
        }
    }
    assert!(matched.into_iter().all(|count| count > 0));
}

#[test]
fn unequal_adjacent_bottom_chamfers_replay_without_double_removing_the_corner() {
    let source = parse(include_str!(
        "../regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let mm = |n| RationalMeasure {
        numerator: n,
        denominator: 1_000_000,
    };
    let chamfer = |size| EdgeOperation::Chamfer {
        setback_first_mm: mm(size),
        setback_second_mm: mm(size),
    };
    let hole = design_face_name("F2/cut", "through_wall", Some("s1"));
    let side = |id| design_face_name("stock-op", "lateral", Some(id));
    let (upper, _) = edit_cap(
        source,
        "cap_end",
        &hole,
        EdgeOperation::Fillet {
            radius_mm: mm(1_000_000),
        },
    );
    let (lower, _) = edit_cap(upper, "cap_start", &hole, chamfer(1_000_000));
    let (earlier, _) = edit_cap(lower, "cap_start", &side("outer-0"), chamfer(250_000));
    let before = audit_operand(&earlier).unwrap();
    let (model, report) = edit_cap(earlier, "cap_start", &side("outer-1"), chamfer(1_000_000));
    let after = audit_operand(&model).unwrap();
    assert_eq!(model.field("operations").unwrap().items().unwrap().len(), 4);
    assert_eq!(after.parents.len(), before.parents.len());
    for parent in &before.parents {
        after.parent(&parent.id).unwrap();
    }
    for r in &before.boundary_regions {
        if r.lineage.field("role").and_then(Json::text) != Ok("treatment")
            || r.lineage.field("operation_id").and_then(Json::text) == Ok("edge-treatment-4")
        {
            continue;
        }
        let other = after
            .boundary_regions
            .iter()
            .find(|f| f.region == r.region && f.lineage == r.lineage)
            .unwrap();
        VolumeInterface {
            first: r.region.clone(),
            second: other.region.clone(),
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        }
        .compare(
            before.parent(&r.region.parent_id).unwrap(),
            after.parent(&r.region.parent_id).unwrap(),
        )
        .unwrap();
    }
    assert_stored_chamfer_planes(&after.conforming_view().unwrap());
    // Subtract the overlap of the two triangular cuts:
    // integral from 0 to 1/4 of (1/4-z)(1-z) dz = 11/384 mm³.
    let expected = 20.0 - 11.0 / 384.0;
    let loss = stored_volume(&before) - stored_volume(&after);
    assert!(
        (loss - expected).abs() <= 2e-8,
        "actual {loss}, expected {expected}"
    );
    let number = |m: RationalMeasure| m.numerator as f64 / m.denominator as f64;
    let c = &report.chains[0];
    assert!(
        (number(c.signed_volume_change_mm3) + expected).abs()
            <= c.signed_volume_error_bound_mm3.map(number).unwrap_or(0.0) + 1e-12
    );
    // Replacing the first setback also changes the following cut's overlap.
    // The overlap grows from 11/384 to 5/48 while the first cut grows by 15/4.
    let (resized, replacement) = edit_cap(model, "cap_start", &side("outer-0"), chamfer(500_000));
    let resized_body = audit_operand(&resized).unwrap();
    let expected_increment = 1411.0 / 384.0;
    let actual_increment = stored_volume(&after) - stored_volume(&resized_body);
    assert!((actual_increment - expected_increment).abs() <= 2e-8);
    let change = &replacement.chains[0];
    assert!(
        (number(change.signed_volume_change_mm3) + expected_increment).abs()
            <= change
                .signed_volume_error_bound_mm3
                .map(number)
                .unwrap_or(0.0)
                + 1e-12
    );
    assert_eq!(
        resized.field("operations").unwrap().items().unwrap().len(),
        4
    );
}
