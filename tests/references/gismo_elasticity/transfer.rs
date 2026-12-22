//! Test-only bridge. The temporary cell IDs below must never become design IDs.
use super::*;
use solidcraft_trivariate::exact::bezier::Q;
use std::collections::{BTreeMap, BTreeSet};

fn text<'a>(j: &'a Json, key: &str) -> &'a str {
    j.field(key).unwrap().text().unwrap()
}
fn items<'a>(j: &'a Json, key: &str) -> &'a [Json] {
    j.field(key).unwrap().items().unwrap()
}
fn side(j: &Json) -> (&str, String) {
    let axis: usize = j.field("axis").unwrap().number().unwrap();
    let upper = j.field("upper").unwrap().bool().unwrap();
    (
        text(j, "native_parent_id"),
        format!("{}{}", ["u", "v", "w"][axis], u8::from(upper)),
    )
}
fn reference_side(j: &Json) -> (&str, String) {
    (text(j, "patch"), text(j, "side").to_owned())
}

// Read the actual binary64 export, not the native coordinates. The archived
// load trace is affine, so integrate uniform traction at its exact centroid.
fn load_check(xml: &str, ordinal: usize, face: &str, expected: &Json) {
    let chunk = geometry_chunk(xml, ordinal);
    let xyz = numeric_values(element_contents(chunk, "coefs"));
    let weights = numeric_values(element_contents(chunk, "weights"));
    assert_eq!(face, "v0");
    let point = |u: usize, w: usize| -> [f64; 3] {
        let i = u + 9 * w;
        assert_eq!(weights[i], weights[0]);
        xyz[3 * i..3 * i + 3].try_into().unwrap()
    };
    let [x, y, z] = point(0, 0);
    let width = point(0, 2)[0] - x;
    let height = point(2, 0)[2] - z;
    for i in 0..3 {
        for j in 0..3 {
            assert_eq!(
                point(i, j),
                [x + width * j as f64 / 2., y, z + height * i as f64 / 2.]
            );
        }
    }
    let area = width * height;
    let force = area * 6.25;
    let moment = [0., (z + height / 2.) * force, -y * force];
    let vector = |key| {
        items(expected, key)
            .iter()
            .map(|n| n.number::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        area,
        expected.field("area_mm2").unwrap().number::<f64>().unwrap()
    );
    assert_eq!(vector("resultant_n"), [force, 0., 0.]);
    assert_eq!(vector("moment_n_mm"), moment);
}

fn check_h0(manifest: &Json, expected: &Json) {
    let path = text(manifest.field("source").unwrap(), "model_path");
    let model = parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut body = NurbsBody::from_legacy(&model).unwrap();
    let cells = items(manifest, "cells");
    assert_eq!(body.parents.len(), cells.len());
    for cell in cells {
        let p = body
            .parents
            .iter_mut()
            .find(|p| p.id == text(cell, "id"))
            .unwrap();
        for axis in 0..3 {
            if p.degrees[axis] < 2 {
                *p = p.elevate_degree(axis, 2).unwrap();
            }
        }
        // Compare the entire lattice modulo ONE projective scale per patch.
        let rows = items(cell, "controls_homogeneous");
        let weight = rows[0].items().unwrap()[3].number::<i128>().unwrap();
        assert_eq!(p.controls.len(), rows.len());
        for (h, row) in p.controls.iter().zip(rows) {
            for k in 0..4 {
                let a = row.items().unwrap()[k].number::<i128>().unwrap();
                assert_eq!(i128::from(h[k]) * weight, a * i128::from(p.controls[0][3]));
            }
        }
    }
    compare_sides_and_loads(&body, manifest, expected);
}

// Every face in this frozen set is a whole Q2 side, u-fastest in XML.
// A design label alone overselects both support and traction. Use all nine
// Cartesian coefficients, not centroids or inferred near-plane distances.
fn lies_in_plane(xml: &str, ordinal: usize, face: &str, plane: &Json) -> bool {
    let xyz = numeric_values(element_contents(geometry_chunk(xml, ordinal), "coefs"));
    assert_eq!(xyz.len(), 3 * 27);
    let stride = match face.as_bytes()[0] {
        b'u' => 1,
        b'v' => 3,
        b'w' => 9,
        _ => panic!("unknown face axis"),
    };
    let edge = if face.ends_with('1') { 2 } else { 0 };
    let axis = plane.field("axis").unwrap().number::<usize>().unwrap();
    let coordinate = plane
        .field("coordinate_mm")
        .unwrap()
        .number::<f64>()
        .unwrap();
    (0..27)
        .filter(|i| (i / stride) % 3 == edge)
        .all(|i| xyz[3 * i + axis] == coordinate)
}

fn compare_sides_and_loads(body: &NurbsBody, manifest: &Json, expected: &Json) {
    let exported = export_native_parent_representation(body).unwrap();
    assert_geometry_matches(body, &exported);
    let map = &exported.boundary_map_json;
    let links = |rows: &[Json], reference: bool| -> BTreeSet<_> {
        rows.iter()
            .map(|j| {
                let key = |s| {
                    let v = j.field(s).unwrap();
                    let (id, face) = if reference {
                        reference_side(v)
                    } else {
                        side(v)
                    };
                    (id.to_owned(), face)
                };
                (
                    key("first"),
                    key("second"),
                    j.field("orientation").unwrap().to_string(),
                )
            })
            .collect()
    };
    assert_eq!(
        items(map, "interfaces").len(),
        items(manifest, "c0_faces").len()
    );
    assert_eq!(
        links(items(map, "interfaces"), false),
        links(items(manifest, "c0_faces"), true)
    );
    let boundaries: BTreeMap<_, _> = items(map, "design_boundary_regions")
        .iter()
        .map(|v| {
            let s = v.field("side").unwrap();
            (
                side(s),
                (
                    text(v, "feature"),
                    s.field("gismo_id").unwrap().number::<usize>().unwrap(),
                ),
            )
        })
        .collect();
    assert_eq!(
        boundaries.len(),
        items(map, "design_boundary_regions").len()
    );
    let sets = manifest.field("frozen_boundary_sets").unwrap();
    for (key, feature, plane) in [
        ("support_faces", "support_feature", "support_plane"),
        ("load_faces", "load_feature", "load_plane"),
    ] {
        let plane = sets.field(plane).unwrap();
        let addresses: BTreeSet<_> = boundaries
            .iter()
            .filter_map(|(addr, &(name, i))| {
                (name == text(sets, feature)
                    && lies_in_plane(&exported.geometry_xml, i, &addr.1, plane))
                .then_some(addr.clone())
            })
            .collect();
        assert!(
            boundaries
                .values()
                .filter(|(name, _)| *name == text(sets, feature))
                .count()
                > addresses.len()
        );
        assert_eq!(
            addresses,
            items(sets, key).iter().map(reference_side).collect()
        );
        for face in items(sets, key) {
            let addr = reference_side(face);
            let (name, index) = boundaries[&addr];
            assert_eq!(name, text(sets, feature));
            assert_eq!(
                addr.0,
                text(
                    &items(&exported.geometry_map_json, "parents")[index],
                    "native_parent_id"
                )
            );
            if key == "load_faces" {
                load_check(&exported.geometry_xml, index, &addr.1, expected);
            }
        }
    }
}

#[test]
fn fieldcraft_h0_controls_incidence_and_uniform_traction() {
    let loads = parse(include_str!("traction.json")).unwrap();
    for case in ["x40_y80", "x50_y74", "x51_y74", "x64_y64", "x80_y40"] {
        let filename =
            format!("tests/references/gismo_elasticity/manifests/fieldcraft_{case}_h0.json");
        let m = parse(&std::fs::read_to_string(filename).unwrap()).unwrap();
        check_h0(&m, loads.field(case).unwrap());
    }
}

// Generalize the two-parent test in 0bb73ff6: a partial contact of width a
// on a side of width b. Child axes are swapped with one reversed direction.
fn contact(a: i64, b: i64, swap: bool) -> NurbsBody {
    let mut parents = vec![];
    for small in [false, true] {
        let mut p = seeded_parent(0);
        p.id = if small {
            "small-parent"
        } else {
            "large-parent"
        }
        .into();
        for (i, h) in p.controls.iter_mut().enumerate() {
            let i = i as i64;
            let (u, v, w) = (i / 4, i / 2 % 2, i % 2);
            *h = match (small, swap) {
                (false, _) => [u, b * v, w, 1],
                (true, false) => [1 + u, a * v, w, 1],
                (true, true) => [1 + u, a * w, 1 - v, 1],
            };
        }
        parents.push(p);
    }
    let mut body = body(parents);
    let mut first = BoundaryRegion::whole(&body.parents[0], 0, true).unwrap();
    let second = BoundaryRegion::whole(&body.parents[1], 0, false).unwrap();
    body.boundary_regions.retain(|r| r.region != second);
    let remaining = body
        .boundary_regions
        .iter_mut()
        .find(|r| r.region == first)
        .unwrap();
    let split = ratio(i128::from(a), i128::from(b));
    remaining.region.domain[0][0] = split;
    first.domain[0][1] = split;
    body.interfaces.push(VolumeInterface {
        first,
        second,
        orientation: Orientation {
            swap,
            flip_first: false,
            flip_second: swap,
        },
    });
    body
}

// The existing parent exporter must refuse partial interfaces. Only convert
// a *copy* of a certified conforming view. Keep reserved parent_region data
// in the original view, separate from the metadata of the transient body.
fn temporary(body: &NurbsBody) -> NurbsBody {
    let snapshot = body.to_json();
    assert_eq!(
        export_native_parent_representation(body).err(),
        Some("refused:gismo_partial_interface_not_supported_by_multipatch")
    );
    assert!(body.conforming_view_with_budget(2).is_err());
    let view = body.conforming_view_with_budget(3).unwrap();
    let origins: BTreeMap<_, _> = items(&view, "parent_cells")
        .iter()
        .map(|j| (text(j, "block"), text(j, "parent")))
        .collect();
    assert_eq!(origins.len(), 3);
    let mut input = view.clone();
    let Json::Object(fields) = &mut input else {
        unreachable!()
    };
    let Json::Array(faces) = fields.get_mut("design_faces").unwrap() else {
        unreachable!()
    };
    for face in faces {
        let Json::Object(f) = face else {
            unreachable!()
        };
        let region = f.remove("parent_region").unwrap();
        assert_eq!(origins[f["block"].text().unwrap()], text(&region, "parent"));
    }
    let derived = NurbsBody::from_legacy(&input).unwrap();
    let out = export_native_parent_representation(&derived).unwrap();
    assert_geometry_matches(&derived, &out);
    let links = items(&out.boundary_map_json, "interfaces");
    assert_eq!(links.len(), 2);
    let joins: Vec<_> = links
        .iter()
        .filter(|j| {
            origins[side(j.field("first").unwrap()).0]
                != origins[side(j.field("second").unwrap()).0]
        })
        .collect();
    assert_eq!(joins.len(), 1);
    let orientation = joins[0].field("orientation").unwrap();
    assert_eq!(
        orientation.field("swap").unwrap().bool().unwrap(),
        body.interfaces[0].orientation.swap
    );
    assert_eq!(
        orientation.field("flip_first").unwrap().bool().unwrap(),
        false
    );
    assert_eq!(
        orientation.field("flip_second").unwrap().bool().unwrap(),
        body.interfaces[0].orientation.flip_second
    );
    assert_eq!(items(&out.boundary_map_json, "external_sides").len(), 14);
    assert_eq!(body.to_json(), snapshot);
    derived
}

#[test]
fn archived_partial_positions_and_parent_derivatives() {
    let source = contact(1, 2, true);
    let derived = temporary(&source);
    let as_ratio = |v: &Json| {
        let a = v.items().unwrap();
        ratio(a[0].number().unwrap(), a[1].number().unwrap())
    };
    let as_q = |v: &Json| {
        let n = as_ratio(v);
        Q::new(n.numerator().into(), n.denominator().into())
    };
    let view = source.conforming_view().unwrap();
    for fixture in [
        include_str!("exact-sample.json"),
        include_str!("swapped-reversed-exact-sample.json"),
    ] {
        let sample = parse(fixture).unwrap();
        let id = text(&sample, "temporary_block_id");
        let cell = items(&view, "parent_cells")
            .iter()
            .find(|j| text(j, "block") == id)
            .unwrap();
        let point = |k| std::array::from_fn(|i| as_ratio(&items(&sample, k)[i]));
        let child = derived
            .parent(id)
            .unwrap()
            .evaluate(point("fraction"))
            .unwrap();
        let parent = source
            .parent(text(cell, "parent"))
            .unwrap()
            .evaluate(point("parameter"))
            .unwrap();
        assert_eq!(child.point, parent.point);
        for i in 0..3 {
            assert_eq!(parent.point[i], as_q(&items(&sample, "position")[i]));
            let interval = items(cell, "domain")[i].items().unwrap();
            let width = as_q(&interval[1]) - as_q(&interval[0]);
            for k in 0..3 {
                let dx = as_q(&items(&sample, "dX_dparam")[k].items().unwrap()[i]);
                assert_eq!(parent.derivatives[i][k], dx);
                assert_eq!(child.derivatives[i][k], dx * &width);
            }
        }
    }
}

#[test]
fn partial_contacts_and_misoriented_near_misses() {
    for seed in 0..50 {
        let mut b = contact(1 + (seed * 13 % 31) as i64, 33 + seed as i64, seed % 2 == 0);
        temporary(&b);
        for pose in [Pose::AxisPermutation, Pose::Translate, Pose::UniformScale] {
            temporary(&posed_body(&b, pose, seed));
        }
        b.interfaces[0].orientation.flip_first = true;
        let before = b.to_json();
        assert!(b.conforming_view().is_err());
        assert_eq!(b.to_json(), before);
    }
}
