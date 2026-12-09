use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use solidcraft_trivariate::nurbs_interface::BoundaryRegion;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    blind_pocket, blind_pocket_with_mode, CircularBlindPocket, PocketConstruction,
    PocketConstructionMode, PocketEntry, PocketFrame,
};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn rectangle_prism(
    width: i64,
    height: i64,
    depth: i64,
    axes: [[i64; 3]; 3],
    origin: [i64; 3],
) -> NurbsBody {
    quadrilateral_prism(
        [[0, 0], [width, 0], [0, height], [width, height]],
        depth,
        axes,
        origin,
    )
}

fn quadrilateral_prism(
    corners: [[i64; 2]; 4],
    depth: i64,
    axes: [[i64; 3]; 3],
    origin: [i64; 3],
) -> NurbsBody {
    let knots = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                let [x, y] = match (i, j) {
                    (0, 0) => corners[0], // lower-left
                    (1, 0) => corners[1], // lower-right
                    (0, 1) => corners[2], // upper-left
                    (1, 1) => corners[3], // upper-right
                    _ => unreachable!(),
                };
                let local = [x, y, k as i64 * depth];
                let world: [i64; 3] = std::array::from_fn(|a| {
                    origin[a]
                        + axes[0][a] * local[0]
                        + axes[1][a] * local[1]
                        + axes[2][a] * local[2]
                });
                controls.push([world[0], world[1], world[2], 1]);
            }
        }
    }
    let parent = NurbsVolume {
        id: "stock".into(),
        degrees: [1, 1, 1],
        knots: [knots.clone(), knots.clone(), knots],
        shape: [2, 2, 2],
        controls,
    };
    let boundary_regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .map(|(axis, upper)| DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: "stock".into(),
                axis,
                upper,
                domain: [[Ratio::zero(), Ratio::one()]; 2],
            },
            feature: format!("stock/face/{axis}/{upper}"),
            lineage: Json::Null,
            metadata: Json::Object(Default::default()),
        })
        .collect();
    NurbsBody {
        parents: vec![parent],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn integer_sqrt(value: i64) -> i64 {
    let mut low = 0;
    let mut high = value + 1;
    while high - low > 1 {
        let middle = low + (high - low) / 2;
        if middle * middle <= value {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

fn quadrilateral_clearance_bounds(corners: [[i64; 2]; 4], centre: &[Q; 2]) -> (Q, Q) {
    let perimeter = [corners[0], corners[1], corners[3], corners[2]];
    let mut lower: Option<Q> = None;
    let mut upper: Option<Q> = None;
    for index in 0..perimeter.len() {
        let start = perimeter[index];
        let end = perimeter[(index + 1) % perimeter.len()];
        let dx = end[0] - start[0];
        let dy = end[1] - start[1];
        let cross = Q::from_integer(dx.into()) * (&centre[1] - Q::from_integer(start[1].into()))
            - Q::from_integer(dy.into()) * (&centre[0] - Q::from_integer(start[0].into()));
        assert!(cross > q(0, 1), "generated circle centre must be inside");

        // L1 is at least the Euclidean edge length, giving a conservative
        // rational lower bound on the centre-to-edge distance.
        let l1 = dx.abs() + dy.abs();
        let lower_bound = &cross / Q::from_integer(l1.into());
        lower = Some(match lower {
            Some(current) if current < lower_bound => current,
            _ => lower_bound,
        });

        // floor(sqrt(dx^2 + dy^2)) is no greater than the exact edge length,
        // so this is a rational upper bound used to make a strict near miss.
        let length_floor = integer_sqrt(dx * dx + dy * dy);
        let upper_bound = &cross / Q::from_integer(length_floor.into());
        upper = Some(match upper {
            Some(current) if current < upper_bound => current,
            _ => upper_bound,
        });
    }
    (
        lower.expect("four positive edge clearances"),
        upper.expect("four positive edge clearances"),
    )
}

struct SkewedPocketCase {
    source: NurbsBody,
    frame: PocketFrame,
    request: CircularBlindPocket,
    near_miss_radius: Q,
}

fn skewed_quadrilateral_case(case: usize, seed: u64) -> SkewedPocketCase {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let right_shifts = [-3, -2, -1, 1, 2, 3];
    let other_shifts = [-2, -1, 0, 1, 2];
    let scale = [1, 2, 3][case % 3];
    let width = (12 + ((seed >> 8) % 6) as i64) * scale;
    let height = (12 + ((seed >> 17) % 6) as i64) * scale;
    let depth = (6 + ((seed >> 26) % 5) as i64) * scale;
    let left_shift = other_shifts[(case * 3 + 1) % other_shifts.len()] * scale;
    let right_shift = right_shifts[(case * 5 + 2) % right_shifts.len()] * scale;
    let top_shift = other_shifts[(case * 2 + 3) % other_shifts.len()] * scale;
    // Tensor order is lower-left, lower-right, upper-left, upper-right.
    let corners = [
        [0, 0],
        [width, 0],
        [left_shift, height],
        [width + right_shift, height + top_shift],
    ];
    let perimeter = [corners[0], corners[1], corners[3], corners[2]];
    for index in 0..perimeter.len() {
        let a = perimeter[index];
        let b = perimeter[(index + 1) % perimeter.len()];
        let c = perimeter[(index + 2) % perimeter.len()];
        assert!(
            (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]) > 0,
            "generated quadrilateral must be strictly convex: case {case}"
        );
    }

    let weights = [
        1 + (case % 4) as i64,
        1 + ((case * 3 + 1) % 5) as i64,
        1 + ((case * 2 + 2) % 6) as i64,
        1 + ((case * 5 + 4) % 3) as i64,
    ];
    let weight_sum = weights.iter().sum::<i64>();
    let centre: [Q; 2] = std::array::from_fn(|axis| {
        let numerator = corners
            .iter()
            .zip(weights)
            .map(|(point, weight)| point[axis] * weight)
            .sum();
        q(numerator, weight_sum)
    });
    let (clearance_lower, clearance_upper) = quadrilateral_clearance_bounds(corners, &centre);
    let radius = clearance_lower * q(1, 3);
    let near_miss_radius = clearance_upper + q(scale, 1000);
    let axes = frames[case % frames.len()];
    let origin = [
        case as i64 * 7 - 130,
        31 - case as i64 * 3,
        11 + case as i64 % 9,
    ];
    let source = quadrilateral_prism(corners, depth, axes, origin);
    let request = CircularBlindPocket {
        contour: format!("skewed-pocket-{case}"),
        operation_id: format!("skewed-op-{case}"),
        entity: format!("skewed-circle-{case}"),
        centre,
        radius,
        depth: q(depth * [1, 2, 3, 4][case % 4], [5, 5, 7, 5][case % 4]),
        entry: if case % 2 == 0 {
            PocketEntry::Upper
        } else {
            PocketEntry::Lower
        },
    };
    SkewedPocketCase {
        source,
        frame: frame(origin, axes),
        request,
        near_miss_radius,
    }
}

fn frame(origin: [i64; 3], axes: [[i64; 3]; 3]) -> PocketFrame {
    PocketFrame {
        origin: origin.map(|value| q(value, 1)),
        x_axis: axes[0].map(|value| q(value, 1)),
        y_axis: axes[1].map(|value| q(value, 1)),
        normal: axes[2].map(|value| q(value, 1)),
    }
}

#[test]
fn circular_blind_pocket_accepts_fifty_seeded_prisms_with_invariances() {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let mut seed = 0x5eed_cafe_u64;
    let mut accepted = 0;
    for case in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let scale = if case % 2 == 0 { 1 } else { 2 };
        let width = (4 + ((seed >> 8) % 5) as i64) * scale;
        let height = (5 + ((seed >> 16) % 5) as i64) * scale;
        let depth = (4 + ((seed >> 24) % 4) as i64) * scale;
        let radius = q(width.min(height), 4);
        let axes = frames[case % frames.len()];
        let origin = [case as i64 * 3 - 60, 17 - case as i64, 5 + case as i64 % 7];
        let source = rectangle_prism(width, height, depth, axes, origin);
        source.validate_structure().unwrap();
        let baseline = source.clone();
        let request = CircularBlindPocket {
            contour: format!("pocket-{case}"),
            operation_id: format!("op-pocket-{case}"),
            entity: format!("circle-{case}"),
            centre: [q(width, 2), q(height, 2)],
            radius: radius.clone(),
            depth: q(depth, 3),
            entry: if case % 2 == 0 {
                PocketEntry::Upper
            } else {
                PocketEntry::Lower
            },
        };
        let result = blind_pocket(&source, &request, &frame(origin, axes))
            .unwrap_or_else(|error| panic!("seeded case {case} refused: {error}"));
        assert_eq!(source, baseline, "source mutated for case {case}");
        assert_eq!(
            result.construction,
            PocketConstruction::CompactCoons,
            "seeded case {case} used regular fallback: {:?}",
            result.construction
        );
        assert_eq!(result.body.parents.len(), 5, "case {case}");
        assert_eq!(result.created.len(), 5, "case {case}");
        assert!(result.body.validate_structure().is_ok(), "case {case}");
        assert!(
            result.body.validate_interface_orientation().is_ok(),
            "case {case}"
        );
        if case < 3 {
            let step = result
                .body
                .export_step_split_edges()
                .unwrap_or_else(|error| panic!("STEP export failed for case {case}: {error}"));
            assert!(
                step.contains("CLOSED_SHELL"),
                "STEP shell missing for case {case}"
            );
        }
        accepted += 1;
    }
    assert_eq!(accepted, 50);
}

#[test]
fn circular_blind_pocket_compact_generator_varies_centres_radii_and_depths() {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let centre_offsets = [q(-3, 4), q(-1, 2), q(0, 1), q(1, 2), q(3, 4)];
    let radius_denominators = [3, 4, 5, 6];
    let depth_ratios = [(1, 5), (1, 3), (1, 2), (4, 5)];
    let mut seed = 0xc011_5eed_u64;
    for case in 0..50 {
        seed = seed
            .wrapping_mul(2862933555777941757)
            .wrapping_add(3037000493);
        let scale = if case % 2 == 0 { 1 } else { 2 };
        let width = (4 + ((seed >> 10) % 5) as i64) * scale;
        let height = (5 + ((seed >> 19) % 5) as i64) * scale;
        let depth = (4 + ((seed >> 28) % 4) as i64) * scale;
        let radius = q(width.min(height), radius_denominators[case % 4]);
        let margin = q(width.min(height), 20);
        let x_room = q(width, 2) - &radius - &margin;
        let y_room = q(height, 2) - &radius - &margin;
        assert!(x_room > q(0, 1) && y_room > q(0, 1), "case {case}");
        let centre = [
            q(width, 2) + &x_room * &centre_offsets[case % 5],
            q(height, 2) + &y_room * &centre_offsets[(case * 3 + 1) % 5],
        ];
        let axes = frames[case % frames.len()];
        let origin = [
            case as i64 * 5 - 100,
            23 - case as i64 * 2,
            9 + case as i64 % 7,
        ];
        let source = rectangle_prism(width, height, depth, axes, origin);
        let baseline = source.clone();
        let (depth_num, depth_den) = depth_ratios[case % depth_ratios.len()];
        let request = CircularBlindPocket {
            contour: format!("eccentric-pocket-{case}"),
            operation_id: format!("eccentric-op-{case}"),
            entity: format!("eccentric-circle-{case}"),
            centre,
            radius,
            depth: q(depth * depth_num, depth_den),
            entry: if case % 2 == 0 {
                PocketEntry::Upper
            } else {
                PocketEntry::Lower
            },
        };
        let result = blind_pocket(&source, &request, &frame(origin, axes))
            .unwrap_or_else(|error| panic!("eccentric case {case} refused: {error}"));
        assert_eq!(source, baseline, "source mutated for case {case}");
        assert_eq!(
            result.construction,
            PocketConstruction::CompactCoons,
            "eccentric case {case} used fallback: {:?}",
            result.construction
        );
        assert_eq!(result.body.parents.len(), 5, "case {case}");
        assert!(result.body.validate_structure().is_ok(), "case {case}");
        assert!(
            result.body.validate_interface_orientation().is_ok(),
            "case {case}"
        );
    }
}

#[test]
fn circular_blind_pocket_compact_generator_accepts_skewed_quadrilateral_prisms() {
    let mut seed = 0x7a1f_4c29_u64;
    let mut accepted = 0;
    for case in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let input = skewed_quadrilateral_case(case, seed);
        let baseline = input.source.clone();
        let result = blind_pocket(&input.source, &input.request, &input.frame)
            .unwrap_or_else(|error| panic!("skewed quadrilateral case {case} refused: {error}"));
        assert_eq!(input.source, baseline, "source mutated for case {case}");
        assert_eq!(
            result.construction,
            PocketConstruction::CompactCoons,
            "case {case} did not use the compact construction"
        );
        assert_eq!(result.body.parents.len(), 5, "case {case}");
        assert_eq!(result.created.len(), 5, "case {case}");
        assert!(result.body.validate_structure().is_ok(), "case {case}");
        assert!(
            result.body.validate_interface_orientation().is_ok(),
            "case {case}"
        );

        let mut near_miss = input.request.clone();
        near_miss.radius = input.near_miss_radius;
        assert_eq!(
            blind_pocket(&input.source, &near_miss, &input.frame),
            Err("through_cut_crosses_parent_boundary"),
            "near-miss refusal for case {case}"
        );
        assert_eq!(input.source, baseline, "refusal mutated case {case}");
        accepted += 1;
    }
    assert_eq!(accepted, 50);
}

#[test]
fn symmetric_owner_witness_uses_five_persistent_parents() {
    let axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let origin = [0, 0, 0];
    let source = rectangle_prism(6, 8, 5, axes, origin);
    let request = CircularBlindPocket {
        contour: "pocket-symmetric-witness".into(),
        operation_id: "op-symmetric-witness".into(),
        entity: "circle-symmetric-witness".into(),
        centre: [q(3, 1), q(4, 1)],
        radius: q(2, 1),
        depth: q(2, 1),
        entry: PocketEntry::Upper,
    };
    let result = blind_pocket(&source, &request, &frame(origin, axes)).unwrap();
    assert_eq!(result.construction, PocketConstruction::CompactCoons);
    assert_eq!(result.body.parents.len(), 5);
    assert_eq!(result.created.len(), 5);
    assert!(result.body.validate_structure().is_ok());
    assert!(result.body.validate_interface_orientation().is_ok());
}

#[test]
#[ignore = "bounded deterministic search for a natural regular fallback witness"]
fn bounded_compact_fallback_search() {
    let mut seed = 0xfa11_bacc_u64;
    let mut counts = FallbackSearchCounts::default();
    for case in 0..64 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let input = fallback_search_case(case, seed);
        let outcome = probe_fallback_case(&input);
        if counts.record(outcome) {
            println!(
                "FOUND tested={} case={} seed={:#x} stats={:?} size={}x{}x{} center={:?} radius={} depth={} axes={:?} origin={:?}",
                case + 1,
                input.index,
                input.seed,
                counts,
                input.width,
                input.height,
                input.stock_depth,
                input.request.centre,
                input.request.radius,
                input.request.depth,
                input.axes,
                input.origin
            );
            return;
        }
    }
    println!("No natural fallback in 64 requests: {counts:?}");
}

#[derive(Debug, Default)]
struct FallbackSearchCounts {
    compact_successes: usize,
    candidate_failures: usize,
    non_candidate_refusals: usize,
    regular_refusals: usize,
}

impl FallbackSearchCounts {
    fn record(&mut self, outcome: FallbackSearchOutcome) -> bool {
        match outcome {
            FallbackSearchOutcome::Compact => self.compact_successes += 1,
            FallbackSearchOutcome::NonCandidateRefusal => self.non_candidate_refusals += 1,
            FallbackSearchOutcome::RegularRefusal => {
                self.candidate_failures += 1;
                self.regular_refusals += 1;
            }
            FallbackSearchOutcome::Fallback => self.candidate_failures += 1,
        }
        matches!(outcome, FallbackSearchOutcome::Fallback)
    }
}

#[derive(Clone, Copy, Debug)]
enum FallbackSearchOutcome {
    Compact,
    NonCandidateRefusal,
    RegularRefusal,
    Fallback,
}

struct FallbackSearchCase {
    index: usize,
    seed: u64,
    width: i64,
    height: i64,
    stock_depth: i64,
    axes: [[i64; 3]; 3],
    origin: [i64; 3],
    source: NurbsBody,
    request: CircularBlindPocket,
    frame: PocketFrame,
}

fn fallback_search_case(case: usize, seed: u64) -> FallbackSearchCase {
    let frames = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    ];
    let denominators = [5, 7, 11, 13, 17, 101, 1009];
    let radius_factors = [(1, 2), (3, 4), (9, 10), (99, 100)];
    let depth_factors = [(1, 20), (1, 5), (1, 2), (9, 10), (99, 100)];
    let width = 4 + ((seed >> 9) % 12) as i64;
    let height = 4 + ((seed >> 21) % 12) as i64;
    let stock_depth = 3 + ((seed >> 34) % 12) as i64;
    let denominator = denominators[case % denominators.len()];
    let x_numerator = 1 + ((seed >> 3) % (denominator - 1) as u64) as i64;
    let y_numerator = 1 + ((seed >> 15) % (denominator - 1) as u64) as i64;
    let centre = [
        q(width * x_numerator, denominator),
        q(height * y_numerator, denominator),
    ];
    let margins = [
        centre[0].clone(),
        q(width, 1) - &centre[0],
        centre[1].clone(),
        q(height, 1) - &centre[1],
    ];
    let clearance = margins.into_iter().min().unwrap();
    let (radius_num, radius_den) = radius_factors[case % radius_factors.len()];
    let radius = &clearance * q(radius_num, radius_den);
    let (depth_num, depth_den) = depth_factors[case % depth_factors.len()];
    let depth = q(stock_depth * depth_num, depth_den);
    let axes = frames[case % frames.len()];
    let origin = [
        case as i64 * 7 - 200,
        19 - case as i64,
        11 + case as i64 % 9,
    ];
    FallbackSearchCase {
        index: case,
        seed,
        width,
        height,
        stock_depth,
        axes,
        origin,
        source: rectangle_prism(width, height, stock_depth, axes, origin),
        request: CircularBlindPocket {
            contour: format!("fallback-search-{case}"),
            operation_id: format!("fallback-search-op-{case}"),
            entity: format!("fallback-search-circle-{case}"),
            centre,
            radius,
            depth,
            entry: if case % 2 == 0 {
                PocketEntry::Upper
            } else {
                PocketEntry::Lower
            },
        },
        frame: frame(origin, axes),
    }
}

fn probe_fallback_case(input: &FallbackSearchCase) -> FallbackSearchOutcome {
    let compact = blind_pocket_with_mode(
        &input.source,
        &input.request,
        &input.frame,
        PocketConstructionMode::CompactOnly,
    );
    let Err(reason) = compact else {
        return FallbackSearchOutcome::Compact;
    };
    if !is_compact_candidate_or_capacity_failure(&reason) {
        return FallbackSearchOutcome::NonCandidateRefusal;
    }
    let regular = blind_pocket_with_mode(
        &input.source,
        &input.request,
        &input.frame,
        PocketConstructionMode::RegularOnly,
    );
    let Ok(regular) = regular else {
        return FallbackSearchOutcome::RegularRefusal;
    };
    assert_eq!(regular.body.parents.len(), 9);
    regular.body.validate_structure().unwrap();
    regular.body.validate_interface_orientation().unwrap();
    let automatic = blind_pocket(&input.source, &input.request, &input.frame)
        .expect("a certified regular fallback should be selected automatically");
    assert!(matches!(
        automatic.construction,
        PocketConstruction::RegularNine { .. }
    ));
    FallbackSearchOutcome::Fallback
}

#[test]
fn compact_storage_overflow_selects_valid_regular_fallback() {
    // This is the first natural compact-capacity fallback found by the bounded
    // search (case 19, seed 0x29a0b9fb2aff5848); keep it as a fixed regression.
    let axes = [[0, 1, 0], [0, 0, 1], [1, 0, 0]];
    let origin = [-67, 0, 12];
    let source = rectangle_prism(8, 7, 13, axes, origin);
    let baseline = source.clone();
    let request = CircularBlindPocket {
        contour: "pocket-storage-fallback".into(),
        operation_id: "op-storage-fallback".into(),
        entity: "circle-storage-fallback".into(),
        centre: [q(752, 101), q(413, 101)],
        radius: q(1386, 2525),
        depth: q(1287, 100),
        entry: PocketEntry::Upper,
    };
    let pocket_frame = frame(origin, axes);
    assert_eq!(
        blind_pocket_with_mode(
            &source,
            &request,
            &pocket_frame,
            PocketConstructionMode::CompactOnly,
        ),
        Err("blind_pocket_coefficients_exceed_storage")
    );
    let regular = blind_pocket_with_mode(
        &source,
        &request,
        &pocket_frame,
        PocketConstructionMode::RegularOnly,
    )
    .expect("the regular construction supports this exact positive-clearance request");
    assert_eq!(regular.body.parents.len(), 9);
    regular.body.validate_structure().unwrap();
    regular.body.validate_interface_orientation().unwrap();
    let automatic = blind_pocket(&source, &request, &pocket_frame).unwrap();
    assert_eq!(
        automatic.construction,
        PocketConstruction::RegularNine {
            fallback_reason: "blind_pocket_compact_coefficients_exceed_storage",
        }
    );
    assert_eq!(automatic.body.parents.len(), 9);
    assert_eq!(automatic.body, regular.body);
    assert_eq!(source, baseline);
}

fn is_compact_candidate_or_capacity_failure(reason: &str) -> bool {
    reason.contains("compact_jacobian_negative")
        || reason.contains("compact_jacobian_indeterminate")
        || reason.contains("compact_weight_negative")
        || reason.contains("compact_weight_indeterminate")
        || reason.contains("coefficients_exceed_storage")
        || reason.contains("frame_overflow")
}

#[test]
#[ignore = "manual export of Rust-generated comparison bodies for the IGA benchmark"]
fn write_owner_iga_comparison_bodies() {
    let output = std::env::var_os("SCT_BLIND_POCKET_IGA_OUT")
        .expect("set SCT_BLIND_POCKET_IGA_OUT to an output directory under /tmp");
    let output = std::path::PathBuf::from(output);
    std::fs::create_dir_all(&output).unwrap();
    let axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let origin = [0, 0, 0];
    let source = rectangle_prism(6, 8, 5, axes, origin);
    let request = CircularBlindPocket {
        contour: "pocket-iga-witness".into(),
        operation_id: "op-iga-witness".into(),
        entity: "circle-iga-witness".into(),
        centre: [q(3, 1), q(4, 1)],
        radius: q(2, 1),
        depth: q(2, 1),
        entry: PocketEntry::Upper,
    };
    for (name, mode, expected) in [
        ("compact", PocketConstructionMode::CompactOnly, 5),
        ("regular", PocketConstructionMode::RegularOnly, 9),
    ] {
        let result = blind_pocket_with_mode(&source, &request, &frame(origin, axes), mode)
            .unwrap_or_else(|error| panic!("{name} construction refused: {error}"));
        assert_eq!(result.body.parents.len(), expected, "{name} parent count");
        std::fs::write(
            output.join(format!("{name}-body.json")),
            result.body.to_json().to_string(),
        )
        .unwrap();
    }
    std::fs::write(
        output.join("README.md"),
        "# Rust-generated blind pocket IGA witness\n\n\
         Source: 6 x 8 x 5 mm rectangular prism; circular pocket center (3, 4) mm, radius 2 mm, depth 2 mm from the upper face.\n\
         `compact-body.json` and `regular-body.json` were generated directly by `blind_pocket_with_mode` from the current Rust source.\n\
         Both files contain the full audited `NurbsBody` JSON and are not Python reconstructions.\n",
    )
    .unwrap();
}

#[test]
fn blind_pocket_refusals_are_atomic_and_typed() {
    let axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let origin = [0, 0, 0];
    let source = rectangle_prism(4, 4, 3, axes, origin);
    let baseline = source.clone();
    let mut request = CircularBlindPocket {
        contour: "pocket-invalid".into(),
        operation_id: "op-invalid".into(),
        entity: "circle-invalid".into(),
        centre: [q(2, 1), q(2, 1)],
        radius: q(1, 2),
        depth: q(3, 1),
        entry: PocketEntry::Upper,
    };
    assert_eq!(
        blind_pocket(&source, &request, &frame(origin, axes)),
        Err("blind_pocket_depth_outside_parent")
    );
    assert_eq!(source, baseline);

    request.depth = q(1, 1);
    request.centre[0] = q(1, 10);
    assert_eq!(
        blind_pocket(&source, &request, &frame(origin, axes)),
        Err("through_cut_crosses_parent_boundary")
    );
    assert_eq!(source, baseline);

    let mut invalid_frame = frame(origin, axes);
    invalid_frame.x_axis[0] = q(2, 1);
    assert_eq!(
        blind_pocket(&source, &request, &invalid_frame),
        Err("blind_pocket_frame_not_orthonormal")
    );
    assert_eq!(source, baseline);
}

#[test]
#[ignore = "external OCCT witness; set SCT_BLIND_POCKET_STEP_PATH and run explicitly"]
fn circular_blind_pocket_exports_step_for_external_volume_audit() {
    let axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let origin = [0, 0, 0];
    let source = rectangle_prism(8, 8, 5, axes, origin);
    let request = CircularBlindPocket {
        contour: "pocket-oracle".into(),
        operation_id: "op-oracle".into(),
        entity: "circle-oracle".into(),
        centre: [q(4, 1), q(4, 1)],
        radius: q(2, 1),
        depth: q(5, 3),
        entry: PocketEntry::Upper,
    };
    let result = blind_pocket(&source, &request, &frame(origin, axes)).unwrap();
    let step = result.body.export_step_split_edges().unwrap();
    let output = std::env::var_os("SCT_BLIND_POCKET_STEP_PATH")
        .expect("set SCT_BLIND_POCKET_STEP_PATH for the external OCCT audit");
    std::fs::write(output, step).expect("write STEP oracle witness");
}
