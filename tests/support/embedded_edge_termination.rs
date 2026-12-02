//! Exploratory W+F+R witness for an embedded-edge termination at a planar
//! pocket floor. This is not wired to the public treatment operator.
use std::collections::{BTreeMap, BTreeSet};

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    json::Json,
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, RationalLength, TangentSegment, Vector2,
    },
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
    spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus},
};

type Point = [Q; 2];

#[derive(Clone)]
struct Pole {
    point: Point,
    weight: Q,
}

type CurveSpan = Vec<Pole>;
type Section = Vec<[Pole; 2]>;

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn point(x: Q, y: Q) -> Point {
    [x, y]
}

fn linear_span(start: Point, end: Point) -> CurveSpan {
    vec![
        Pole {
            point: start,
            weight: Q::one(),
        },
        Pole {
            point: end,
            weight: Q::one(),
        },
    ]
}

fn quadratic_line_span(start: Point, end: Point, weights: [&Q; 3]) -> CurveSpan {
    let midpoint = std::array::from_fn(|axis| (&start[axis] + &end[axis]) / q(2, 1));
    [start, midpoint, end]
        .into_iter()
        .zip(weights)
        .map(|(point, weight)| Pole {
            point,
            weight: weight.clone(),
        })
        .collect()
}

fn pole_from_homogeneous(control: [Q; 3]) -> Pole {
    Pole {
        point: [
            control[0].clone() / &control[2],
            control[1].clone() / &control[2],
        ],
        weight: control[2].clone(),
    }
}

fn split_conic_half(controls: &[[i128; 3]]) -> (CurveSpan, CurveSpan) {
    assert_eq!(controls.len(), 3);
    let h: [[Q; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| Q::from_integer(BigInt::from(controls[i][j])))
    });
    let average =
        |a: &[Q; 3], b: &[Q; 3]| std::array::from_fn(|axis| (&a[axis] + &b[axis]) / q(2, 1));
    let h01 = average(&h[0], &h[1]);
    let h12 = average(&h[1], &h[2]);
    let middle = average(&h01, &h12);
    let left = [h[0].clone(), h01, middle.clone()]
        .into_iter()
        .map(pole_from_homogeneous)
        .collect();
    let right = [middle, h12, h[2].clone()]
        .into_iter()
        .map(pole_from_homogeneous)
        .collect();
    (left, right)
}

fn join_spans(spans: &[CurveSpan]) -> Vec<Pole> {
    let mut result = Vec::new();
    for (index, span) in spans.iter().enumerate() {
        result.extend(span.iter().skip(usize::from(index > 0)).cloned());
    }
    result
}

fn reverse_spans(spans: &[CurveSpan]) -> Vec<CurveSpan> {
    spans
        .iter()
        .rev()
        .map(|span| span.iter().rev().cloned().collect())
        .collect()
}

fn source_outer(a: &Q, setback: &Q) -> Vec<CurveSpan> {
    let origin = point(Q::zero(), Q::zero());
    vec![
        linear_span(
            point(a.clone(), Q::zero()),
            point(setback.clone(), Q::zero()),
        ),
        linear_span(point(setback.clone(), Q::zero()), origin.clone()),
        linear_span(origin, point(Q::zero(), setback.clone())),
        linear_span(
            point(Q::zero(), setback.clone()),
            point(Q::zero(), a.clone()),
        ),
    ]
}

fn chamfer_outer(a: &Q, setback: &Q) -> Vec<CurveSpan> {
    let midpoint = point(setback / q(2, 1), setback / q(2, 1));
    vec![
        linear_span(
            point(a.clone(), Q::zero()),
            point(setback.clone(), Q::zero()),
        ),
        linear_span(point(setback.clone(), Q::zero()), midpoint.clone()),
        linear_span(midpoint, point(Q::zero(), setback.clone())),
        linear_span(
            point(Q::zero(), setback.clone()),
            point(Q::zero(), a.clone()),
        ),
    ]
}

fn quadratic_lines(points: &[Point], weights: &[Q]) -> Vec<CurveSpan> {
    assert_eq!(weights.len(), 2 * points.len() - 1);
    (0..points.len() - 1)
        .map(|span| {
            quadratic_line_span(
                points[span].clone(),
                points[span + 1].clone(),
                [
                    &weights[2 * span],
                    &weights[2 * span + 1],
                    &weights[2 * span + 2],
                ],
            )
        })
        .collect()
}

fn elevate_linear_spans(spans: &[CurveSpan]) -> Vec<CurveSpan> {
    let points: Vec<_> = join_spans(spans)
        .into_iter()
        .map(|pole| pole.point)
        .collect();
    quadratic_lines(&points, &vec![Q::one(); 2 * points.len() - 1])
}

fn fillet_outer(a: &Q, radius: &Q) -> (Vec<CurveSpan>, Vec<CurveSpan>) {
    let profile = construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: TangentSegment {
            name: "x-rail".into(),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 1, y: 0 },
            extent: None,
        },
        second: TangentSegment {
            name: "y-rail".into(),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x: 0, y: 1 },
            extent: None,
        },
        operation: ProfileOperation::Fillet {
            radius: RationalLength::new(
                radius.numer().to_i128().unwrap(),
                radius.denom().to_i128().unwrap(),
            ),
        },
        material: MaterialOrientation::LeftOfFirstRail,
    })
    .unwrap();
    let (arc_first, arc_second) = split_conic_half(&profile.controls);
    let first_contact = arc_first[0].clone();
    let second_contact = arc_second[2].clone();
    assert_eq!(first_contact.point, point(radius.clone(), Q::zero()));
    assert_eq!(second_contact.point, point(Q::zero(), radius.clone()));
    let first_weight = first_contact.weight.clone();
    let last_weight = second_contact.weight.clone();
    let target = vec![
        quadratic_line_span(
            point(a.clone(), Q::zero()),
            first_contact.point.clone(),
            [&first_weight, &first_weight, &first_weight],
        ),
        arc_first,
        arc_second,
        quadratic_line_span(
            second_contact.point,
            point(Q::zero(), a.clone()),
            [&last_weight, &last_weight, &last_weight],
        ),
    ];
    let target_controls = join_spans(&target);
    let weights: Vec<_> = target_controls
        .iter()
        .map(|pole| pole.weight.clone())
        .collect();
    let source_points: Vec<_> = join_spans(&source_outer(a, radius))
        .into_iter()
        .map(|pole| pole.point)
        .collect();
    let source = quadratic_lines(&source_points, &weights);
    (source, target)
}

fn w_inner(a: &Q, b: &Q) -> Vec<CurveSpan> {
    let mid = (a - b) / q(2, 1);
    vec![
        linear_span(point(-b.clone(), a.clone()), point(-b.clone(), mid.clone())),
        linear_span(point(-b.clone(), mid), point(-b.clone(), -b.clone())),
        linear_span(point(-b.clone(), -b.clone()), point(Q::zero(), -b.clone())),
        linear_span(point(Q::zero(), -b.clone()), point(a.clone(), -b.clone())),
    ]
}

fn f_inner(a: &Q, c: &Q) -> Vec<CurveSpan> {
    let mid = (a + c) / q(2, 1);
    vec![
        linear_span(point(a.clone(), c.clone()), point(mid.clone(), c.clone())),
        linear_span(point(mid.clone(), c.clone()), point(c.clone(), c.clone())),
        linear_span(point(c.clone(), c.clone()), point(c.clone(), mid.clone())),
        linear_span(point(c.clone(), mid), point(c.clone(), a.clone())),
    ]
}

fn section(inner: &[CurveSpan], outer: &[CurveSpan]) -> Section {
    let inner = join_spans(inner);
    let outer = join_spans(outer);
    assert_eq!(inner.len(), outer.len());
    inner.into_iter().zip(outer).map(|(i, o)| [i, o]).collect()
}

fn ratio(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}

fn linear_u_knots() -> Vec<Ratio> {
    vec![
        ratio(0, 1),
        ratio(0, 1),
        ratio(1, 2),
        ratio(1, 1),
        ratio(3, 2),
        ratio(2, 1),
        ratio(2, 1),
    ]
}

fn quadratic_u_knots() -> Vec<Ratio> {
    vec![
        ratio(0, 1),
        ratio(0, 1),
        ratio(0, 1),
        ratio(1, 2),
        ratio(1, 2),
        ratio(1, 1),
        ratio(1, 1),
        ratio(3, 2),
        ratio(3, 2),
        ratio(2, 1),
        ratio(2, 1),
        ratio(2, 1),
    ]
}

fn split_square_knots() -> Vec<Ratio> {
    vec![
        ratio(0, 1),
        ratio(0, 1),
        ratio(1, 2),
        ratio(1, 1),
        ratio(1, 1),
    ]
}

fn unit_knots() -> Vec<Ratio> {
    vec![ratio(0, 1), ratio(0, 1), ratio(1, 1), ratio(1, 1)]
}

fn encode(controls: &[[Q; 4]]) -> Vec<[i64; 4]> {
    let denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |common, value| common.lcm(value.denom()));
    let integers: Vec<[BigInt; 4]> = controls
        .iter()
        .map(|control| {
            std::array::from_fn(|axis| {
                control[axis].numer() * (&denominator / control[axis].denom())
            })
        })
        .collect();
    let divisor = integers
        .iter()
        .flatten()
        .fold(BigInt::zero(), |gcd, value| gcd.gcd(value));
    integers
        .iter()
        .map(|control| std::array::from_fn(|axis| (&control[axis] / &divisor).to_i64().unwrap()))
        .collect()
}

fn homogeneous(pole: &Pole, z: &Q) -> [Q; 4] {
    [
        &pole.point[0] * &pole.weight,
        &pole.point[1] * &pole.weight,
        z * &pole.weight,
        pole.weight.clone(),
    ]
}

fn volume(
    id: &str,
    start: &Section,
    end: &Section,
    u_degree: usize,
    u_knots: Vec<Ratio>,
    v_knots: Vec<Ratio>,
    z0: Q,
    z1: Q,
) -> NurbsVolume {
    assert_eq!(start.len(), end.len());
    let mut controls = Vec::new();
    for u in 0..start.len() {
        for v in 0..2 {
            let a = &start[u][v];
            let b = &end[u][v];
            assert_eq!(a.weight, b.weight);
            controls.push(homogeneous(a, &z0));
            controls.push(homogeneous(b, &z1));
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [u_degree, 1, 1],
        knots: [u_knots, v_knots, unit_knots()],
        shape: [start.len(), 2, 2],
        controls: encode(&controls),
    }
}

fn prism(id: &str, section: &Section, z0: Q, z1: Q) -> NurbsVolume {
    let (degree, knots) = section_basis(section);
    volume(id, section, section, degree, knots, unit_knots(), z0, z1)
}

fn lower_transition(id: &str, from: &Section, to: &Section) -> NurbsVolume {
    let (degree, knots) = section_basis(from);
    volume(
        id,
        from,
        to,
        degree,
        knots,
        unit_knots(),
        q(-1, 1),
        Q::zero(),
    )
}

fn section_basis(section: &Section) -> (usize, Vec<Ratio>) {
    match section.len() {
        5 => (1, linear_u_knots()),
        9 => (2, quadratic_u_knots()),
        count => panic!("unsupported section control count: {count}"),
    }
}

fn rational_square_parent(id: &str, a: &Q, c: &Q) -> NurbsVolume {
    let values = [Q::zero(), q(1, 2), Q::one()];
    let mut controls = Vec::new();
    for u in &values {
        for v in &values {
            for z in [q(-1, 1), Q::zero()] {
                let x = a + (c - a) * u;
                let y = a + (c - a) * v;
                controls.push([x, y, z, Q::one()]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [1, 1, 1],
        knots: [split_square_knots(), split_square_knots(), unit_knots()],
        shape: [3, 3, 2],
        controls: encode(&controls),
    }
}

fn region(parent: &NurbsVolume, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion::whole(parent, axis, upper).unwrap()
}

fn partial(
    parent: &NurbsVolume,
    axis: usize,
    upper: bool,
    domain: [[Ratio; 2]; 2],
) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: parent.id.clone(),
        axis,
        upper,
        domain,
    }
}

fn interfaces(parents: &[NurbsVolume]) -> Vec<VolumeInterface> {
    let get = |id: &str| parents.iter().find(|p| p.id == id).unwrap();
    let identity = Orientation {
        swap: false,
        flip_first: false,
        flip_second: false,
    };
    let reverse_first = Orientation {
        swap: false,
        flip_first: true,
        flip_second: false,
    };
    let w_upper = get("W_upper");
    let w_lower = get("W_lower");
    let f_lower = get("F_lower");
    let r_lower = get("R_lower");
    vec![
        VolumeInterface {
            first: region(w_upper, 2, false),
            second: region(w_lower, 2, true),
            orientation: identity,
        },
        VolumeInterface {
            first: region(w_lower, 1, true),
            second: region(f_lower, 1, true),
            orientation: reverse_first,
        },
        VolumeInterface {
            first: partial(
                f_lower,
                1,
                false,
                [[ratio(0, 1), ratio(1, 1)], [ratio(0, 1), ratio(1, 1)]],
            ),
            second: region(r_lower, 1, true),
            orientation: identity,
        },
        VolumeInterface {
            first: partial(
                f_lower,
                1,
                false,
                [[ratio(1, 1), ratio(2, 1)], [ratio(0, 1), ratio(1, 1)]],
            ),
            second: region(r_lower, 0, true),
            orientation: reverse_first,
        },
    ]
}

fn body(parents: Vec<NurbsVolume>) -> NurbsBody {
    let interfaces = interfaces(&parents);
    let linked: BTreeSet<(String, usize, bool)> = interfaces
        .iter()
        .flat_map(|link| {
            [
                (
                    link.first.parent_id.clone(),
                    link.first.axis,
                    link.first.upper,
                ),
                (
                    link.second.parent_id.clone(),
                    link.second.axis,
                    link.second.upper,
                ),
            ]
        })
        .collect();
    let mut boundary_regions = Vec::new();
    for parent in &parents {
        for axis in 0..3 {
            for upper in [false, true] {
                if linked.contains(&(parent.id.clone(), axis, upper)) {
                    continue;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region: region(parent, axis, upper),
                    feature: "local-witness-exterior".into(),
                    lineage: Json::Null,
                    metadata: Json::Object(BTreeMap::new()),
                });
            }
        }
    }
    NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

#[path = "embedded_edge_termination/proofs.rs"]
mod proofs;

fn witness(treated: bool, setback: &Q) -> NurbsBody {
    let a = q(2, 1);
    let b = q(1, 1);
    let c = q(1, 1);
    let outer_source = source_outer(&a, setback);
    let outer_target = chamfer_outer(&a, setback);
    let inner_w = w_inner(&a, &b);
    let inner_f = f_inner(&a, &c);

    let w_start = section(&inner_w, &reverse_spans(&outer_source));
    let w_end = section(&inner_w, &reverse_spans(&outer_target));
    let f_start = section(&inner_f, &outer_source);
    let f_end = section(&inner_f, &outer_target);
    let (w_upper, w_lower, f_lower) = if treated {
        (
            prism("W_upper", &w_end, Q::zero(), q(4, 1)),
            lower_transition("W_lower", &w_start, &w_end),
            lower_transition("F_lower", &f_start, &f_end),
        )
    } else {
        (
            prism("W_upper", &w_start, Q::zero(), q(4, 1)),
            lower_transition("W_lower", &w_start, &w_start),
            lower_transition("F_lower", &f_start, &f_start),
        )
    };
    let r_lower = rational_square_parent("R_lower", &a, &c);
    body(vec![w_upper, w_lower, f_lower, r_lower])
}

fn fillet_witness(treated: bool, radius: &Q) -> NurbsBody {
    let a = q(2, 1);
    let b = q(1, 1);
    let c = q(1, 1);
    let (outer_source, outer_target) = fillet_outer(&a, radius);
    let inner_w = elevate_linear_spans(&w_inner(&a, &b));
    let inner_f = elevate_linear_spans(&f_inner(&a, &c));
    let w_start = section(&inner_w, &reverse_spans(&outer_source));
    let w_end = section(&inner_w, &reverse_spans(&outer_target));
    let f_start = section(&inner_f, &outer_source);
    let f_end = section(&inner_f, &outer_target);
    let (w_upper, w_lower, f_lower) = if treated {
        (
            prism("W_upper", &w_end, Q::zero(), q(4, 1)),
            lower_transition("W_lower", &w_start, &w_end),
            lower_transition("F_lower", &f_start, &f_end),
        )
    } else {
        (
            prism("W_upper", &w_start, Q::zero(), q(4, 1)),
            lower_transition("W_lower", &w_start, &w_start),
            lower_transition("F_lower", &f_start, &f_start),
        )
    };
    body(vec![
        w_upper,
        w_lower,
        f_lower,
        rational_square_parent("R_lower", &a, &c),
    ])
}

#[test]
fn shared_profile_split_is_an_exact_quarter_circle() {
    let radius = q(1, 4);
    let (_, target) = fillet_outer(&q(2, 1), &radius);
    assert_eq!(target.len(), 4);
    assert!(target.iter().all(|span| span.len() == 3));
    proofs::assert_quarter_conic_on_circle(&target[1..3], &radius);
    assert_eq!(target[0][2].point, target[1][0].point);
    assert_eq!(target[2][2].point, target[3][0].point);
}

#[test]
fn chamfered_wfr_parent_stays_conforming_and_preserves_lower_domain() {
    let a = q(2, 1);
    let b = q(1, 1);
    let c = q(1, 1);
    let setback = q(1, 4);
    let outer_source = source_outer(&a, &setback);
    let outer_target = chamfer_outer(&a, &setback);
    let inner_w = w_inner(&a, &b);
    let inner_f = f_inner(&a, &c);
    let w_source = section(&inner_w, &reverse_spans(&outer_source));
    let w_target = section(&inner_w, &reverse_spans(&outer_target));
    let f_source = section(&inner_f, &outer_source);
    let f_target = section(&inner_f, &outer_target);
    proofs::assert_ruled_cells_stay_strictly_convex(&w_source, &w_target);
    proofs::assert_ruled_cells_stay_strictly_convex(&f_source, &f_target);
    for index in 0..w_source.len() {
        assert_eq!(
            w_source[index][1].point,
            f_source[w_source.len() - 1 - index][1].point
        );
        assert_eq!(
            w_target[index][1].point,
            f_target[w_target.len() - 1 - index][1].point
        );
        assert_eq!(w_source[index][0].point, w_target[index][0].point);
        assert_eq!(f_source[index][0].point, f_target[index][0].point);
    }

    let source = witness(false, &q(1, 4));
    let candidate = witness(true, &q(1, 4));
    proofs::certify_body(&source);
    proofs::certify_body(&candidate);
    proofs::assert_section_partition_disjoint(&w_source, &w_target, &f_source, &f_target, &a, &c);
    assert_eq!(source.parents.len(), candidate.parents.len());
    assert_eq!(
        source
            .parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<BTreeSet<_>>(),
        candidate
            .parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<BTreeSet<_>>(),
    );
    proofs::assert_lower_external_traces_fixed(&source, &candidate);
    assert!(candidate.interfaces[1].orientation.flip_first);
    assert!(!candidate.interfaces[1].orientation.flip_second);
    assert!(!candidate.interfaces[1].orientation.swap);
    assert!(!candidate.interfaces[2].orientation.flip_first);
    assert!(!candidate.interfaces[2].orientation.flip_second);
    assert!(!candidate.interfaces[2].orientation.swap);
    assert!(candidate.interfaces[3].orientation.flip_first);
    assert!(!candidate.interfaces[3].orientation.flip_second);
    assert!(!candidate.interfaces[3].orientation.swap);
    assert!(source.interfaces.iter().all(|interface| interface
        .compare(
            source.parent(&interface.first.parent_id).unwrap(),
            source.parent(&interface.second.parent_id).unwrap(),
        )
        .is_ok()));
    let lower_ids = ["W_lower", "F_lower", "R_lower"];
    assert_eq!(proofs::body_volume(&source, &lower_ids), q(9, 1));
    assert_eq!(proofs::body_volume(&candidate, &lower_ids), q(9, 1));
    // The W/F section areas change by +/- 1/32 at z=0. The lower maps
    // interpolate linearly over height one, so the exact volume transfer is
    // half that amount: +/- 1/64, with zero net material change.
    assert_eq!(
        proofs::stored_volume(candidate.parent("W_lower").unwrap())
            - proofs::stored_volume(source.parent("W_lower").unwrap()),
        q(1, 64),
    );
    assert_eq!(
        proofs::stored_volume(candidate.parent("F_lower").unwrap())
            - proofs::stored_volume(source.parent("F_lower").unwrap()),
        q(-1, 64),
    );
    assert_eq!(
        proofs::stored_volume(candidate.parent("R_lower").unwrap())
            - proofs::stored_volume(source.parent("R_lower").unwrap()),
        Q::zero(),
    );
    let stored_delta = proofs::stored_volume(candidate.parent("W_upper").unwrap())
        - proofs::stored_volume(source.parent("W_upper").unwrap());
    let oracle_delta = q(1, 2) * &setback * &setback * q(4, 1);
    assert_eq!(stored_delta, oracle_delta);
    assert_eq!(oracle_delta, q(1, 8));
}

#[test]
fn filleted_wfr_parent_stays_conforming_and_preserves_lower_domain() {
    let radius = q(1, 4);
    let a = q(2, 1);
    let (outer_source, outer_target) = fillet_outer(&a, &radius);
    proofs::assert_quarter_conic_on_circle(&outer_target[1..3], &radius);
    let inner_w = elevate_linear_spans(&w_inner(&a, &q(1, 1)));
    let inner_f = elevate_linear_spans(&f_inner(&a, &q(1, 1)));
    let w_source_section = section(&inner_w, &reverse_spans(&outer_source));
    let w_target_section = section(&inner_w, &reverse_spans(&outer_target));
    let f_source_section = section(&inner_f, &outer_source);
    let f_target_section = section(&inner_f, &outer_target);
    let source = fillet_witness(false, &radius);
    let candidate = fillet_witness(true, &radius);
    proofs::certify_body(&source);
    proofs::certify_body(&candidate);
    proofs::assert_section_partition_disjoint(
        &w_source_section,
        &w_target_section,
        &f_source_section,
        &f_target_section,
        &a,
        &q(1, 1),
    );
    assert_eq!(source.parents.len(), candidate.parents.len());
    assert_eq!(
        source
            .parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<BTreeSet<_>>(),
        candidate
            .parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<BTreeSet<_>>(),
    );
    proofs::assert_lower_external_traces_fixed(&source, &candidate);
    for model in [&source, &candidate] {
        assert!(model.interfaces.iter().all(|interface| interface
            .compare(
                model.parent(&interface.first.parent_id).unwrap(),
                model.parent(&interface.second.parent_id).unwrap(),
            )
            .is_ok()));
    }
    assert_eq!(candidate.interfaces[1].orientation.flip_first, true);
    assert_eq!(candidate.interfaces[3].orientation.flip_first, true);
    // The pairwise hull separation proof plus positive orientation excludes
    // overlap; exact W/F/R interface cancellation and unchanged external
    // traces therefore preserve the lower material domain for every height.
    proofs::assert_stored_fillet_volume_oracle(
        source.parent("W_upper").unwrap(),
        candidate.parent("W_upper").unwrap(),
        &radius,
        &q(4, 1),
    );
}

#[test]
#[should_panic(expected = "boundary face 0=true changed")]
fn boundary_face_check_detects_change_to_terminal_degree_row() {
    let source = fillet_witness(false, &q(1, 4));
    let mut changed = source.parent("W_upper").unwrap().clone();
    let u = changed.shape[0] - 1;
    let index = (u * changed.shape[1]) * changed.shape[2];
    let weight = changed.controls[index][3];
    changed.controls[index][0] += weight;
    proofs::assert_boundary_face_equal(source.parent("W_upper").unwrap(), &changed, 0, true);
}

#[test]
fn r_parent_cells_follow_u_times_two_plus_v_and_tile_the_section() {
    let parent = rational_square_parent("R_lower", &q(2, 1), &q(1, 1));
    let cells = parent.extract_bezier().unwrap();
    assert_eq!(cells.len(), 4);
    let coordinates = [q(2, 1), q(3, 2), q(1, 1)];
    for u in 0..2 {
        for v in 0..2 {
            let index = u * 2 + v;
            let cell = &cells[index];
            assert_eq!(
                cell.domain[0],
                [ratio(u as i128, 2), ratio((u + 1) as i128, 2)]
            );
            assert_eq!(
                cell.domain[1],
                [ratio(v as i128, 2), ratio((v + 1) as i128, 2)]
            );
            let expected = [
                point(coordinates[u].clone(), coordinates[v].clone()),
                point(coordinates[u].clone(), coordinates[v + 1].clone()),
                point(coordinates[u + 1].clone(), coordinates[v].clone()),
                point(coordinates[u + 1].clone(), coordinates[v + 1].clone()),
            ];
            for (slot, expected_point) in expected.iter().enumerate() {
                let i = slot / 2;
                let j = slot % 2;
                let control = cell.block.controls[(i * 2 + j) * 2];
                assert_eq!(
                    [
                        Q::new(control[0].into(), control[3].into()),
                        Q::new(control[1].into(), control[3].into()),
                    ],
                    *expected_point
                );
            }
        }
    }
}
