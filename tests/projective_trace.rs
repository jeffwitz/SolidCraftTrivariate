//! Cross-block interfaces with different positive homogeneous polynomial
//! gauges. Equality is pointwise in the declared tensor parameters, not only
//! equality of the physical face locus or sampled points.

use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::audit_complex,
    incidence::{enumerate_faces, BlockSide},
    spatial_certificate::CertificateStatus,
};

fn left_cube() -> BracketBlock {
    let mut controls = Vec::new();
    for x in 0..=1 {
        for y in 0..=1 {
            for z in 0..=1 {
                controls.push([x, y, z, 1]);
            }
        }
    }
    BracketBlock {
        id: "left".into(),
        degrees: [1, 1, 1],
        controls,
    }
}

fn gauged_right_cube() -> BracketBlock {
    // Multiplying (x,v,z,1) by 1+v and expressing it at v-degree2 gives,
    // after multiplication by2, weights[2,3,4], Y coefficients[0,1,4].
    let mut controls = Vec::new();
    for x in 1..=2 {
        for (weight, y) in [(2, 0), (3, 1), (4, 4)] {
            for z in 0..=1 {
                controls.push([weight * x, y, weight * z, weight]);
            }
        }
    }
    BracketBlock {
        id: "right".into(),
        degrees: [1, 2, 1],
        controls,
    }
}

fn turned_parameters(block: &BracketBlock) -> BracketBlock {
    // New(u,v,w)=old(u,1-w,v). The swap and reversal preserve orientation.
    let mut controls = Vec::new();
    for i in 0..=1 {
        for j in 0..=1 {
            for k in 0..=2 {
                controls.push(block.controls[(i * 3 + 2 - k) * 2 + j]);
            }
        }
    }
    BracketBlock {
        id: block.id.clone(),
        degrees: [1, 1, 2],
        controls,
    }
}

fn outside_inventory() -> Vec<(BlockSide, String)> {
    let mut faces = Vec::new();
    for (id, shared_upper) in [("left", true), ("right", false)] {
        for axis in 0..3 {
            for upper in [false, true] {
                if axis == 0 && upper == shared_upper {
                    continue;
                }
                faces.push((
                    BlockSide {
                        block: id.into(),
                        axis,
                        upper,
                    },
                    format!("{id}/{axis}/{upper}"),
                ));
            }
        }
    }
    faces
}

#[test]
fn positive_polynomial_gauges_sew_an_exact_interface_and_closed_shell() {
    for right in [gauged_right_cube(), turned_parameters(&gauged_right_cube())] {
        let blocks = [left_cube(), right];
        let incidence =
            enumerate_faces(&blocks).expect("equivalent rational traces must match exactly");
        assert_eq!(incidence.interfaces.len(), 1);
        assert_eq!(incidence.exterior.len(), 10);
        assert!(incidence.collapsed.is_empty());
        let audit = audit_complex(&blocks, &outside_inventory())
            .expect("the physical two-cube solid is closed");
        assert_eq!(audit.boundary_components, 1);
        assert!(audit
            .blocks
            .iter()
            .all(|block| block.status == CertificateStatus::Valid));
    }
}

#[test]
fn a_changed_trace_pole_cannot_be_hidden_by_homogeneous_gauge_matching() {
    let mut right = gauged_right_cube();
    right.controls[2][0] += 1;
    let blocks = [left_cube(), right];
    assert!(enumerate_faces(&blocks).is_err());
    assert!(audit_complex(&blocks, &outside_inventory()).is_err());
}

#[test]
fn equal_face_loci_with_different_parameterizations_are_not_exact_traces() {
    let mut right = gauged_right_cube();
    for i in 0..=1 {
        for j in 0..=2 {
            for k in 0..=1 {
                right.controls[(i * 3 + j) * 2 + k] =
                    [1 + i as i64, if j == 2 { 1 } else { 0 }, k as i64, 1];
            }
        }
    }
    // Right face covers the same unit square, but y=v^2 and y=v differ on
    // the interior. No swap/reversal provides the missing reparameterization.
    let blocks = [left_cube(), right];
    assert!(enumerate_faces(&blocks).is_err());
    assert!(audit_complex(&blocks, &outside_inventory()).is_err());
}
