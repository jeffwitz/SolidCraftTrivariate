//! Rail qualification is separate from the strict and isolated tests.
#[path = "../references/tangent_strip.rs"]
mod reference;
use reference::wedge;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    nurbs_body::WideNurbsBody,
    section_patches::{certify_contact_spans, certify_regular_spans, certify_vertex_spans},
};

fn cycle(body: &mut WideNurbsBody) {
    let p = &mut body.parents[0];
    let [a, b, c] = p.shape;
    let old = p.controls.clone();
    for i in 0..a {
        for j in 0..b {
            for k in 0..c {
                let [x, y, z, w] = old[(i * b + j) * c + k];
                p.controls[(k * a + i) * b + j] = [z, x, y, w];
            }
        }
    }
    p.shape.rotate_right(1);
    p.degrees.rotate_right(1);
    p.knots.rotate_right(1);
    for f in &mut body.boundary_regions {
        f.region.axis = (f.region.axis + 1) % 3;
    }
}

#[test]
fn the_only_zero_of_a_tangent_strip_is_an_extruded_point() {
    let mut seed = 0x16fb_56c1_u32;
    let mut draw = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i128::from(seed >> 19)
    };
    for _ in 0..50 {
        let r = 1 + draw();
        let mut b = wedge(3 * r + draw(), r, 1 + draw());
        for axis in [2, 0, 1] {
            b.validate_structure().unwrap();
            let report = certify_contact_spans(&b).unwrap();
            assert!(report.vertices.is_empty());
            let [line] = report.rails.as_slice() else {
                panic!("expected a single rail")
            };
            assert_eq!(line.axis, axis);
            for (end, at) in line.ends.iter().enumerate() {
                assert_eq!(
                    at[axis],
                    if end == 1 {
                        Ratio::one()
                    } else {
                        Ratio::zero()
                    }
                );
                assert_eq!(at[(axis + 1) % 3], Ratio::zero());
                assert_eq!(at[(axis + 2) % 3], Ratio::one());
            }
            assert!(certify_regular_spans(&b).is_err());
            assert!(certify_vertex_spans(&b).is_err());
            cycle(&mut b);
            let scale = 1 + draw() % 5;
            let shift = [draw(), -draw(), draw()];
            for h in &mut b.parents[0].controls {
                for i in 0..3 {
                    h[i] = scale * h[i] + shift[i] * h[3]
                }
            }
        }
    }
}

#[test]
fn a_common_direction_alone_is_insufficient() {
    let b = wedge(43, 9, 12);
    let refuse = |body: &WideNurbsBody| {
        body.validate_structure().unwrap();
        let before = body.clone();
        assert!(certify_contact_spans(body).is_err());
        assert_eq!(body, &before);
    };
    let mut side = b.clone();
    for h in &mut side.parents[0].controls[6..12] {
        h[1] = 0
    }
    refuse(&side);
    let mut flat = b.clone();
    // First derivative of the contact numerator vanishes in one direction.
    for h in &mut flat.parents[0].controls[8..10] {
        h[1] = 0
    }
    refuse(&flat);
    let mut folded = b.clone();
    for h in &mut folded.parents[0].controls[8..10] {
        h[1] = -h[1]
    }
    refuse(&folded);
    let mut not_circle = b.clone();
    for h in &mut not_circle.parents[0].controls[10..12] {
        h[0] += h[3]
    }
    refuse(&not_circle);
    let mut skew = b.clone();
    for h in &mut skew.parents[0].controls {
        h[0] += h[2]
    }
    refuse(&skew);
}
