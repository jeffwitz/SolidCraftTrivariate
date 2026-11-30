use std::collections::BTreeMap;

use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::audit_complex,
    incidence::{enumerate_faces, BlockSide, CollapsedFaceImage, Incidence},
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, RationalLength, TangentSegment, Vector2,
    },
    spatial_certificate::{
        certify_with_collapsed_face, CertificateBudget, CollapsedFaceDeclaration,
        CollapsedGeometryStatus,
    },
};

fn profile(operation: ProfileOperation) -> Vec<[i128; 3]> {
    let rail = |name: &str, direction| TangentSegment {
        name: name.into(),
        corner: Point2 { x: 0, y: 0 },
        direction,
        extent: None,
    };
    construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: rail("x", Vector2 { x: 1, y: 0 }),
        second: rail("y", Vector2 { x: 0, y: 1 }),
        operation,
        material: MaterialOrientation::LeftOfFirstRail,
    })
    .unwrap()
    .controls
}

/// Construct one tensor sector in `(u,t,v)` order. `mirror` is the T2
/// sector; its v controls are reversed so the diagonal is copied onto v=0.
fn sector(id: &str, profile: &[[i128; 3]], length: i64, mirror: bool) -> BracketBlock {
    let mut controls = Vec::with_capacity(8);
    for u in 0..=1_i128 {
        for [fw, tw, weight] in profile.iter().copied() {
            for v in 0..=1_i128 {
                let length_weight = i128::from(length) * weight;
                let (x, y) = if u == 0 {
                    (fw, fw)
                } else if !mirror {
                    if v == 0 {
                        (length_weight, fw)
                    } else {
                        (length_weight, length_weight)
                    }
                } else {
                    if v == 0 {
                        (length_weight, length_weight)
                    } else {
                        (fw, length_weight)
                    }
                };
                controls.push([
                    i64::try_from(x).unwrap(),
                    i64::try_from(y).unwrap(),
                    i64::try_from(-tw).unwrap(),
                    i64::try_from(weight).unwrap(),
                ]);
            }
        }
    }
    BracketBlock {
        id: id.into(),
        degrees: [1, profile.len() - 1, 1],
        controls,
    }
}

fn lower_sector(id: &str, d: i64, h: i64, length: i64, mirror: bool) -> BracketBlock {
    let profile = [[0_i128, i128::from(d), 1], [0, i128::from(h), 1]];
    sector(id, &profile, length, mirror)
}

fn witness() -> Vec<BracketBlock> {
    let d = 2;
    let length = 10;
    let height = 8;
    let upper_profile = profile(ProfileOperation::Chamfer {
        distance_first: RationalLength::new(i128::from(d), 1),
        distance_second: RationalLength::new(i128::from(d), 1),
    });
    assert_eq!(upper_profile, vec![[2, 0, 1], [0, 2, 1]]);
    vec![
        sector("upper-t1", &upper_profile, length, false),
        sector("upper-t2", &upper_profile, length, true),
        lower_sector("lower-t1", d, height, length, false),
        lower_sector("lower-t2", d, height, length, true),
    ]
}

fn fillet_witness() -> (Vec<BracketBlock>, Vec<[i128; 3]>) {
    let d = 2_i64;
    let length = 10_i64;
    let height = 8_i64;
    let upper_profile = profile(ProfileOperation::Fillet {
        radius: RationalLength::new(i128::from(d), 1),
    });
    let blocks = vec![
        sector("upper-t1", &upper_profile, length, false),
        sector("upper-t2", &upper_profile, length, true),
        lower_sector("lower-t1", d, height, length, false),
        lower_sector("lower-t2", d, height, length, true),
    ];
    (blocks, upper_profile)
}

fn point(block: &BracketBlock, i: usize, j: usize, k: usize) -> [i64; 4] {
    let profile_count = block.degrees[1] + 1;
    block.controls[(i * profile_count + j) * 2 + k]
}

fn shell_edge_uses(
    blocks: &[BracketBlock],
    incidence: &Incidence,
) -> BTreeMap<([i128; 3], [i128; 3]), Vec<bool>> {
    let mut edges = BTreeMap::<_, Vec<bool>>::new();
    for side in &incidence.exterior {
        let block = blocks.iter().find(|block| block.id == side.block).unwrap();
        let (p, q) = match side.axis {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let p_degree = block.degrees[p];
        let q_degree = block.degrees[q];
        let at = |i, j| {
            let mut index = [0; 3];
            index[side.axis] = usize::from(side.upper);
            index[p] = i;
            index[q] = j;
            point(block, index[0], index[1], index[2])
        };
        let mut ring = vec![
            at(0, 0),
            at(p_degree, 0),
            at(p_degree, q_degree),
            at(0, q_degree),
        ];
        if !(side.upper ^ (side.axis == 1)) {
            ring.reverse();
        }
        for index in 0..4 {
            let a = ring[index];
            let b = ring[(index + 1) % 4];
            let a = solidcraft_trivariate::exact::normalize_homogeneous(&[a.map(i128::from)])
                .unwrap()[0];
            let b = solidcraft_trivariate::exact::normalize_homogeneous(&[b.map(i128::from)])
                .unwrap()[0];
            if a == b {
                continue;
            }
            let mut ka = [a[0], a[1], a[2]];
            let mut kb = [b[0], b[1], b[2]];
            let forward = ka < kb;
            if !forward {
                std::mem::swap(&mut ka, &mut kb);
            }
            edges.entry((ka, kb)).or_default().push(forward);
        }
    }
    edges
}

fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    (0..k).fold(1.0, |value, index| {
        value * (n - index) as f64 / (index + 1) as f64
    })
}

fn bernstein(n: usize, i: usize, t: f64) -> f64 {
    binomial(n, i) * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32)
}

fn bernstein_derivative(n: usize, i: usize, t: f64) -> f64 {
    if n == 0 {
        return 0.0;
    }
    n as f64
        * (if i > 0 {
            bernstein(n - 1, i - 1, t)
        } else {
            0.0
        } - if i < n { bernstein(n - 1, i, t) } else { 0.0 })
}

/// Evaluate a homogeneous control net directly from Bernstein polynomials.
/// This deliberately does not call the production RationalBezierMap evaluator.
fn homogeneous_value(
    block: &BracketBlock,
    parameters: [f64; 3],
    derivative: Option<usize>,
) -> [f64; 4] {
    let [p, q, r] = block.degrees;
    let degrees = [p, q, r];
    let mut result = [0.0; 4];
    for i in 0..=p {
        for j in 0..=q {
            for k in 0..=r {
                let index = (i * (q + 1) + j) * (r + 1) + k;
                let indices = [i, j, k];
                let mut basis = 1.0;
                for axis in 0..3 {
                    basis *= if derivative == Some(axis) {
                        bernstein_derivative(degrees[axis], indices[axis], parameters[axis])
                    } else {
                        bernstein(degrees[axis], indices[axis], parameters[axis])
                    };
                }
                for component in 0..4 {
                    result[component] += basis * block.controls[index][component] as f64;
                }
            }
        }
    }
    result
}

fn determinant(columns: [[f64; 3]; 3]) -> f64 {
    let [a, b, c] = columns;
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// Independent quadrature of the stored maps. The test-side Bernstein
/// evaluator differentiates the homogeneous net directly. Three-point Gauss
/// integrates u and v; composite Simpson resolves the rational t span.
fn integrated_volume(blocks: &[BracketBlock]) -> f64 {
    let nodes = [0.112_701_665_379_258_3, 0.5, 0.887_298_334_620_741_7];
    let weights = [5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0];
    let panels = 4096_usize;
    blocks
        .iter()
        .map(|block| {
            let mut integral = 0.0;
            for panel in 0..=panels {
                let t = panel as f64 / panels as f64;
                let simpson_weight = if panel == 0 || panel == panels {
                    1.0
                } else if panel % 2 == 0 {
                    2.0
                } else {
                    4.0
                };
                let mut slice = 0.0;
                for (u_index, u) in nodes.iter().enumerate() {
                    for (v_index, v) in nodes.iter().enumerate() {
                        let parameters = [*u, t, *v];
                        let homogeneous = homogeneous_value(block, parameters, None);
                        let derivatives = [
                            homogeneous_value(block, parameters, Some(0)),
                            homogeneous_value(block, parameters, Some(1)),
                            homogeneous_value(block, parameters, Some(2)),
                        ];
                        let weight_squared = homogeneous[3] * homogeneous[3];
                        let columns = std::array::from_fn(|axis| {
                            std::array::from_fn(|component| {
                                (derivatives[axis][component] * homogeneous[3]
                                    - homogeneous[component] * derivatives[axis][3])
                                    / weight_squared
                            })
                        });
                        let jacobian = determinant(columns);
                        assert!(
                            jacobian > -1e-10,
                            "map reversed at {parameters:?}: {jacobian}"
                        );
                        slice += weights[u_index] * weights[v_index] * jacobian;
                    }
                }
                integral += simpson_weight * slice;
            }
            integral / (3.0 * panels as f64)
        })
        .sum()
}

fn assert_closed_witness(blocks: &[BracketBlock]) -> Incidence {
    let incidence = enumerate_faces(blocks).unwrap();
    assert_eq!(incidence.collapsed.len(), 4);
    assert_eq!(incidence.interfaces.len(), 4);
    assert_eq!(incidence.exterior.len(), 12);
    let design_faces = incidence
        .exterior
        .iter()
        .map(|side| {
            (
                side.clone(),
                format!("{}:{}:{}", side.block, side.axis, side.upper),
            )
        })
        .collect::<Vec<_>>();
    let audit = audit_complex(blocks, &design_faces).unwrap();
    assert_eq!(audit.boundary_components, 1);
    assert_eq!(audit.incidence, incidence);
    assert!(audit
        .blocks
        .iter()
        .all(|block| block.collapsed_face_count == 1));
    let edges = shell_edge_uses(blocks, &incidence);
    assert!(!edges.is_empty());
    assert!(
        edges
            .values()
            .all(|uses| uses.len() == 2 && uses[0] != uses[1]),
        "open or nonmanifold shell: {edges:?}"
    );
    incidence
}

fn assert_expected_interfaces(incidence: &Incidence) {
    let expected_interfaces = [
        ("upper-t1", 2, true, "upper-t2", 2, false),
        ("lower-t1", 2, true, "lower-t2", 2, false),
        ("upper-t1", 1, true, "lower-t1", 1, false),
        ("upper-t2", 1, true, "lower-t2", 1, false),
    ];
    for (a, aa, au, b, ba, bu) in expected_interfaces {
        let expected = [
            BlockSide {
                block: a.into(),
                axis: aa,
                upper: au,
            },
            BlockSide {
                block: b.into(),
                axis: ba,
                upper: bu,
            },
        ];
        assert!(
            incidence.interfaces.iter().any(|interface| {
                [interface.first.clone(), interface.second.clone()] == expected
                    || [interface.second.clone(), interface.first.clone()] == expected
            }),
            "missing exact interface {a}:{aa}:{au} / {b}:{ba}:{bu}; got {:?}",
            incidence.interfaces
        );
    }
}

#[test]
fn equal_chamfers_meet_on_a_closed_exact_mitre() {
    let blocks = witness();
    let incidence = enumerate_faces(&blocks).unwrap();
    assert_expected_interfaces(&incidence);
    for collapsed in &incidence.collapsed {
        let block = blocks
            .iter()
            .find(|block| block.id == collapsed.side.block)
            .unwrap();
        let CollapsedFaceImage::Curve { direction, .. } = &collapsed.image else {
            panic!("the polar tile has a curve-image collapse");
        };
        let certificate = certify_with_collapsed_face(
            block.degrees,
            &block.controls,
            CollapsedFaceDeclaration {
                face_axis: collapsed.side.axis,
                upper: collapsed.side.upper,
                collapse_axis: *direction,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid,
            "{certificate:?}"
        );
    }
    // Independent shell-closure oracle: every nonzero boundary coedge is
    // used exactly twice, in opposite directions. Collapsed parameter faces
    // are absent from this inventory, while their nonzero boundary rails are
    // retained by the neighboring exterior faces.
    assert_closed_witness(&blocks);

    // Section proof: at depth s in [0,d], f=d-s is monotone from d to zero.
    // T1 covers f<=y<=x<=L with inverse u=(x-f)/(L-f),
    // v=(y-f)/(x-f); T2 is the symmetric triangle. Their interiors are
    // disjoint and their common diagonal is x=y. Below s=d, f=0. Thus the
    // four blocks cover the whole retained section without overlap.
    let removed_from_blocks = 10.0_f64.powi(2) * 8.0 - integrated_volume(&blocks);
    let removed_oracle = 10.0 * 2.0_f64.powi(2) - 2.0_f64.powi(3) / 3.0;
    assert!((removed_from_blocks - removed_oracle).abs() < 1e-8);
}

#[test]
fn equal_quarter_circle_fillets_meet_on_a_closed_exact_mitre() {
    let (blocks, controls) = fillet_witness();
    assert_eq!(controls, vec![[2, 0, 1], [0, 0, 1], [0, 4, 2]]);
    let incidence = enumerate_faces(&blocks).unwrap();
    assert_expected_interfaces(&incidence);
    assert_closed_witness(&blocks);

    // The conic has f=2(1-s)^2/(1+s^2), depth=4s^2/(1+s^2).
    // Its exact derivatives are f'=-4(1-s^2)/(1+s^2)^2<=0 and
    // depth'=8s/(1+s^2)^2>=0 on [0,1]. The numerator 1-s^2 has Bernstein
    // coefficients [1,1,0], so these signs hold on the entire interval.
    // hence every section is [f,10]^2 split into T1/T2 along x=y. The conic
    // identity is (f-2)^2+(depth-2)^2=4 by polynomial expansion. This
    // construction-specific argument establishes section coverage and
    // non-overlap despite an indeterminate strict Bernstein quotient for the
    // rational fillet map; under D4 that certificate is not a CAD gate.
    // The volume oracle integrates the stored maps with a test-side Bernstein
    // evaluator and compares against the analytic section loss with its π term.
    let blocks_volume = integrated_volume(&blocks);
    let radius = 2.0_f64;
    let length = 10.0_f64;
    let removed_oracle = 2.0 * length * radius.powi(2) * (1.0 - std::f64::consts::PI / 4.0)
        - (5.0 / 3.0 - std::f64::consts::PI / 2.0) * radius.powi(3);
    let removed_from_blocks = length.powi(2) * 8.0 - blocks_volume;
    assert!(
        (removed_from_blocks - removed_oracle).abs() < 2e-7,
        "block volume removed={removed_from_blocks}, analytic={removed_oracle}"
    );
}
