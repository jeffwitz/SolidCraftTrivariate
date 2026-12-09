//! S4.3 pilot (experimental): cap treatments with a compact-support field.
//!
//! For each treated contour class (straight sides, exact circular arcs,
//! certified splines) the compact edit (`edit_cap_compact`) is compared with
//! the qualified global edit (`edit_cap`) over several sizes and band
//! widths. For an accepted compact edit the tests prove, exactly:
//!
//! - the physical boundary is the qualified one: every side face of every
//!   edited parent is the same rational map as with the global field, and
//!   the cap faces stay in their planes (with certified positive Jacobians
//!   and the same boundary, each parent covers the same material);
//! - the interfaces are exact (`validate_structure` inside the editor);
//! - on the box `[band, 1 - band]^2 x [0, 1]` of every edited parent the
//!   edited map equals the original extrusion as a rational map (identity
//!   of the cross-multiplied homogeneous polynomials, checked at a
//!   unisolvent grid of each Bézier cell), although the height gauge of the
//!   treatment span remains in its controls.

use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::exact::bezier::evaluate_tensor;
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{
    self, edit_cap, edit_cap_compact, NativeCapSelection,
};

#[path = "references/edge_generality_corpus.rs"]
mod corpus;
#[path = "references/s4_plates.rs"]
mod plates;
use plates::{spline_and_square_plate, spline_and_square_plate_posed, wall_feature};

fn rq(r: &Ratio) -> Q {
    Q::new(r.numerator().into(), r.denominator().into())
}

fn ratio(q: &Q) -> Ratio {
    use num_traits::ToPrimitive;
    Ratio::new(q.numer().to_i128().unwrap(), q.denom().to_i128().unwrap()).unwrap()
}

/// `volume` refined with every distinct knot of `like` (C0 joints).
fn refined(volume: &NurbsVolume, like: &NurbsVolume) -> NurbsVolume {
    let mut out = volume.clone();
    for axis in 0..3 {
        let mut values: Vec<Q> = like.knots[axis].iter().map(rq).collect();
        values.dedup();
        for v in values {
            if out.knots[axis].iter().any(|k| rq(k) == v) {
                continue;
            }
            out = out.insert_knot(axis, ratio(&v), out.degrees[axis]).unwrap();
        }
    }
    out
}

struct Cell {
    domain: [[Q; 2]; 3],
    degrees: [usize; 3],
    controls: Vec<[Q; 4]>,
}

fn cells(volume: &NurbsVolume) -> Vec<Cell> {
    volume
        .extract_bezier()
        .unwrap()
        .into_iter()
        .map(|c| Cell {
            domain: c.domain.map(|[a, b]| [rq(&a), rq(&b)]),
            degrees: c.block.degrees,
            controls: c
                .block
                .controls
                .iter()
                .map(|h| h.map(|x| Q::from_integer(x.into())))
                .collect(),
        })
        .collect()
}

/// The two cells define the same rational map (on the face `axis = end`
/// only when `face` is given): the cross-multiplied homogeneous identity
/// `A_c B_w = B_c A_w` has degree `da + db` per axis, so it holds when it
/// holds on a grid of `da + db + 1` distinct values per axis.
fn same_map(a: &Cell, b: &Cell, face: Option<(usize, bool)>) -> bool {
    let n: [usize; 3] = std::array::from_fn(|k| a.degrees[k] + b.degrees[k] + 1);
    let values = |k: usize| -> Vec<Q> {
        match face {
            Some((axis, end)) if axis == k => vec![if end { Q::one() } else { Q::zero() }],
            _ => (1..=n[k])
                .map(|i| Q::new((i as i64).into(), ((n[k] + 1) as i64).into()))
                .collect(),
        }
    };
    let (vu, vv, vw) = (values(0), values(1), values(2));
    for u in &vu {
        for v in &vv {
            for w in &vw {
                let t = [u.clone(), v.clone(), w.clone()];
                let pa = evaluate_tensor(a.degrees, &a.controls, &t).unwrap().0;
                let pb = evaluate_tensor(b.degrees, &b.controls, &t).unwrap().0;
                if (0..3).any(|c| &pa[c] * &pb[3] != &pb[c] * &pa[3]) {
                    return false;
                }
            }
        }
    }
    true
}

/// Cells of `edited` paired with the same-domain cells of `other` refined
/// to its knots.
fn paired(edited: &NurbsVolume, other: &NurbsVolume) -> Vec<(Cell, Cell)> {
    let other = cells(&refined(other, edited));
    let mut out = Vec::new();
    for c in cells(edited) {
        let i = other
            .iter()
            .position(|o| o.domain == c.domain)
            .expect("same cell grid after refinement");
        let o = Cell {
            domain: other[i].domain.clone(),
            degrees: other[i].degrees,
            controls: other[i].controls.clone(),
        };
        out.push((c, o));
    }
    out
}

/// Number of cells outside the bands (`[band, 1 - band]` along every banded
/// axis, all w) and how many of them carry the original extrusion map
/// exactly.
fn isolated(
    original: &NurbsVolume,
    edited: &NurbsVolume,
    band: &Q,
    axes: [bool; 2],
) -> (usize, usize) {
    let far = Q::one() - band;
    let mut inside = 0;
    let mut equal = 0;
    for (e, o) in paired(edited, original) {
        let in_box = axes.iter().any(|&a| a)
            && (0..2).all(|k| !axes[k] || (&e.domain[k][0] >= band && e.domain[k][1] <= far));
        if in_box {
            inside += 1;
            if same_map(&e, &o, None) {
                equal += 1;
            }
        }
    }
    (inside, equal)
}

/// Physical side faces (those carrying a design region) of a compact edited
/// parent equal those of the global edit, and its cap faces stay in their
/// planes. Interfaces between parents are interior and may differ.
fn same_physical_boundary(body: &NurbsBody, compact: &NurbsVolume, global: &NurbsVolume) -> bool {
    let physical = |axis: usize, end: bool| {
        body.boundary_regions.iter().any(|r| {
            r.region.parent_id == compact.id && r.region.axis == axis && r.region.upper == end
        })
    };
    for (c, g) in paired(compact, global) {
        for axis in 0..2 {
            for end in [false, true] {
                let at = if end { Q::one() } else { Q::zero() };
                if physical(axis, end)
                    && c.domain[axis][usize::from(end)] == at
                    && !same_map(&c, &g, Some((axis, end)))
                {
                    return false;
                }
            }
        }
    }
    // Cap faces: every control of the w ends at the parent's end heights.
    let [su, sv, sw] = compact.shape;
    for end in [0, sw - 1] {
        let z = |i: usize, j: usize| {
            let h = compact.controls[(i * sv + j) * sw + end];
            Q::new(h[2].into(), h[3].into())
        };
        let z0 = z(0, 0);
        if (0..su).any(|i| (0..sv).any(|j| z(i, j) != z0)) {
            return false;
        }
    }
    true
}

fn op(kind: &str, n: i128, d: i128) -> EdgeOperation {
    let m = RationalMeasure {
        numerator: n,
        denominator: d,
    };
    if kind == "chamfer" {
        EdgeOperation::Chamfer {
            setback_first_mm: m,
            setback_second_mm: m,
        }
    } else {
        EdgeOperation::Fillet { radius_mm: m }
    }
}

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

/// One contour class: compare global and compact edits, prove the compact
/// ones, and return the outcome lines.
fn compare(name: &str, body: &NurbsBody, feature: &str, sizes: &[(i128, i128)]) -> Vec<String> {
    let bands = [q(3, 8), q(1, 4), q(1, 8), q(1, 16)];
    let mut lines = Vec::new();
    for kind in ["fillet", "chamfer"] {
        for &(n, d) in sizes {
            let selection = NativeCapSelection {
                wall_feature: feature.into(),
                upper: true,
            };
            let global = edit_cap(body, &selection, op(kind, n, d));
            let mut row = format!(
                "{name} {kind} {n}/{d}: global {}",
                global
                    .as_ref()
                    .map_or_else(|e| e.to_string(), |_| "ok".into())
            );
            for band in &bands {
                let before = body.clone();
                let outcome = edit_cap_compact(body, &selection, op(kind, n, d), band);
                assert_eq!(body, &before, "input unchanged");
                let text = match (&outcome, &global) {
                    (Ok(compact), Ok(g)) => {
                        let c = &compact.edit;
                        let mut proofs = Vec::new();
                        let mut boxes = (0, 0);
                        for id in &c.changed {
                            let edited = c.body.parents.iter().find(|p| &p.id == id).unwrap();
                            let original = body.parents.iter().find(|p| &p.id == id).unwrap();
                            let reference = g.body.parents.iter().find(|p| &p.id == id).unwrap();
                            proofs.push(same_physical_boundary(&c.body, edited, reference));
                            let (inside, equal) =
                                isolated(original, edited, band, compact.banded[id]);
                            boxes = (boxes.0 + inside, boxes.1 + equal);
                        }
                        assert!(
                            proofs.iter().all(|&p| p),
                            "{row} band {band}: physical boundary"
                        );
                        assert_eq!(boxes.0, boxes.1, "{row} band {band}: isolation box");
                        assert!(boxes.0 > 0);
                        format!(
                            "ok ({} cells certified, {} isolated cells)",
                            c.certified_cells, boxes.0
                        )
                    }
                    (Ok(c), Err(_)) => format!(
                        "ok without global reference ({} cells)",
                        c.edit.certified_cells
                    ),
                    (Err(e), _) => e.to_string(),
                };
                row += &format!("; band {band}: {text}");
            }
            lines.push(row);
        }
    }
    lines
}

fn load(recipe: &solidcraft_trivariate::json::Json) -> NurbsBody {
    NurbsBody::from_json(&section_patches::native_body(recipe).unwrap().to_json()).unwrap()
}

/// Global edits keep no isolated box (the S4 witness), compact ones do.
#[test]
fn compact_field_on_straight_sides() {
    let body = load(&spline_and_square_plate(1.0));
    let (feature, _) = wall_feature(&body, "sk-hole2-op");
    let lines = compare("square", &body, &feature, &[(1, 2), (1, 1), (2, 1)]);
    for l in &lines {
        println!("{l}");
    }
    assert!(lines.iter().all(|l| l.contains(": ok (")), "{lines:#?}");
}

#[test]
#[ignore = "full campaign"]
fn compact_field_on_circular_arcs() {
    let recipe = corpus::recipe(&corpus::Spec {
        id: "compact-circle".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle, corpus::Hole::Square],
        pocket: None,
    });
    let body = load(&recipe);
    let (feature, _) = wall_feature(&body, "hole0-op");
    let lines = compare("circle", &body, &feature, &[(1, 2), (1, 1)]);
    for l in &lines {
        println!("{l}");
    }
    assert!(lines.iter().any(|l| l.contains(": ok (")), "{lines:#?}");
}

#[test]
#[ignore = "full campaign"]
fn compact_field_on_spline_contours() {
    let body = load(&spline_and_square_plate(1.0));
    let (feature, _) = wall_feature(&body, "sk-hole1-op");
    let lines = compare("spline", &body, &feature, &[(1, 2), (1, 1)]);
    for l in &lines {
        println!("{l}");
    }
    assert!(lines.iter().any(|l| l.contains(": ok (")), "{lines:#?}");
}

fn volume_of(body: &NurbsBody, ids: &[String]) -> f64 {
    plates::body_volume(&NurbsBody {
        parents: body
            .parents
            .iter()
            .filter(|p| ids.contains(&p.id))
            .cloned()
            .collect(),
        interfaces: Vec::new(),
        boundary_regions: Vec::new(),
        embedded_edges: Vec::new(),
    })
}

fn point(parent: &NurbsVolume, u: &Q, v: &Q) -> [f64; 2] {
    use num_traits::ToPrimitive;
    let e = parent
        .evaluate([ratio(u), ratio(v), Ratio::new(0, 1).unwrap()])
        .unwrap();
    [e.point[0].to_f64().unwrap(), e.point[1].to_f64().unwrap()]
}

fn quantized(x: f64) -> Q {
    Q::new(((x * 1024.0).round() as i64).into(), 1024.into())
}

/// Decisive criterion of the pilot: after a compact-support fillet of the
/// spline hole, a circle placed in a parent the fillet moved (refused on
/// the globally filleted body, `through_cut_parent_treated`) is cut
/// locally: the parent is split at a band knot line into its exact
/// restriction and a slab proven to carry the original extrusion, the slab
/// is replaced by the ring of the hole; every other parent is
/// byte-identical; the removed volume is the disk times the height; the
/// new hole takes a native chamfer; the body exports a closed STEP.
#[test]
fn through_cut_after_a_compact_fillet_isolates_a_plain_slab() {
    let square = decisive("sk-hole2-op");
    println!("square hole: {square} moved parents cut");
    assert_eq!(
        square, 4,
        "every moved parent of the square ring takes a local cut"
    );
}

/// The same on the spline hole's ring (T3, slow): the slabs are isolated,
/// but the S4.1 ring refuses (`through_cut_side_not_visible`): these
/// parents are not star-shaped from interior points (the S4.1 ring needs
/// every side seen in one monotone sweep from the centre); untreated
/// parents of that ring refuse in the same way.
#[test]
#[ignore = "full campaign"]
fn through_cut_after_a_compact_fillet_on_the_spline_ring() {
    let spline = decisive("sk-hole1-op");
    println!("spline hole: {spline} moved parents cut");
}

/// The decisive run on the ring of one contour; returns how many moved
/// parents took a local cut (refusals are printed).
fn decisive(operation_id: &str) -> usize {
    use section_patches::{through_cut, ThroughCut};
    use std::f64::consts::PI;
    let body = load(&spline_and_square_plate(1.0));
    let (feature, ring) = wall_feature(&body, operation_id);
    let selection = NativeCapSelection {
        wall_feature: feature,
        upper: true,
    };
    let band = q(1, 4);
    let compact = edit_cap_compact(&body, &selection, op("fillet", 1, 2), &band).unwrap();
    let global = edit_cap(&body, &selection, op("fillet", 1, 2)).unwrap();
    let mut accepted = 0;
    for id in ring.iter().filter(|id| compact.edit.changed.contains(id)) {
        let parent = compact
            .edit
            .body
            .parents
            .iter()
            .find(|p| &p.id == id)
            .unwrap();
        let axes = compact.banded[id];
        // Centres at several radial positions outside the bands; radius a
        // fraction of the sampled distance to that box's boundary.
        let lo = |a: usize| if axes[a] { band.clone() } else { Q::zero() };
        let hi = |a: usize| if axes[a] { Q::one() - &band } else { Q::one() };
        let mut found = None;
        let radial = (0..2).find(|&a| axes[a]).unwrap_or(1);
        'search: for s in [q(1, 2), q(13, 20), q(4, 5), q(7, 20), q(1, 5)] {
            let mut uv = [q(1, 2), q(1, 2)];
            uv[radial] = lo(radial) + (hi(radial) - lo(radial)) * &s;
            let c = point(parent, &uv[0], &uv[1]);
            let mut d = f64::INFINITY;
            for i in 0..=32 {
                let s = q(i, 32);
                for (u, v) in [
                    (lo(0) + (hi(0) - lo(0)) * &s, lo(1)),
                    (lo(0) + (hi(0) - lo(0)) * &s, hi(1)),
                    (lo(0), lo(1) + (hi(1) - lo(1)) * &s),
                    (hi(0), lo(1) + (hi(1) - lo(1)) * &s),
                ] {
                    let p = point(parent, &u, &v);
                    d = d.min((p[0] - c[0]).hypot(p[1] - c[1]));
                }
            }
            for fraction in [0.5, 0.25] {
                let cut = ThroughCut {
                    contour: format!("slab-hole-{id}"),
                    operation_id: format!("slab-hole-{id}-op"),
                    entity: "circle".into(),
                    centre: [quantized(c[0]), quantized(c[1])],
                    radius: quantized(fraction * d),
                };
                assert_eq!(
                    through_cut(&global.body, &cut).unwrap_err(),
                    "through_cut_parent_treated",
                    "{id}: the global field leaves no plain slab"
                );
                match through_cut(&compact.edit.body, &cut) {
                    Ok(edit) => {
                        found = Some((cut, edit));
                        break 'search;
                    }
                    Err(e) => println!("{id}: radial {s}, radius fraction {fraction}: {e}"),
                }
            }
        }
        let Some((cut, edit)) = found else {
            continue;
        };
        let split = edit.split.clone().expect("a slab split");
        assert_eq!(&split.parent, id);
        let mut touched = edit.created.clone();
        touched.push(split.rest.clone());
        for p in &compact.edit.body.parents {
            if &p.id != id {
                let same = edit.body.parents.iter().find(|x| x.id == p.id).unwrap();
                assert_eq!(same, p, "{} untouched", p.id);
            }
        }
        let r = {
            use num_traits::ToPrimitive;
            cut.radius.to_f64().unwrap()
        };
        let removed =
            volume_of(&compact.edit.body, &[id.clone()]) - volume_of(&edit.body, &touched);
        let expected = PI * r * r * 8.0;
        assert!(
            (removed - expected).abs() < 1e-5 * expected,
            "{id}: {removed} vs {expected}"
        );
        edit.body.export_step_split_edges().unwrap();
        let hole = NativeCapSelection {
            wall_feature: format!("feature/{}/wall", cut.contour),
            upper: true,
        };
        // Integer-capacity refusals of the editor are reported apart from
        // geometric ones (owner rule); any other refusal fails.
        match edit_cap(&edit.body, &hole, op("chamfer", 1, 16)) {
            Ok(chamfered) => {
                assert!(chamfered.changed.iter().all(|c| edit.created.contains(c)));
                println!("{id}: chamfer of the new hole ok");
            }
            Err(e @ ("native_cap_elevation" | "native_cap_exceeds_native_integers")) => {
                println!("{id}: chamfer of the new hole refused by integer capacity: {e}");
            }
            Err(e) => panic!("{id}: chamfer of the new hole: {e}"),
        }
        println!(
            "{id}: split along axis {} at {}, radius {r:.3}, {} ring cells",
            split.axis, split.at, edit.certified_cells
        );
        accepted += 1;
    }
    accepted
}

#[test]
#[ignore = "diagnostic"]
fn print_cuts_in_untreated_spline_ring() {
    use section_patches::{through_cut, ThroughCut};
    let body = load(&spline_and_square_plate(1.0));
    let (_, ring) = wall_feature(&body, "sk-hole1-op");
    for id in &ring {
        let parent = body.parents.iter().find(|p| &p.id == id).unwrap();
        for (u, v) in [(q(1, 2), q(1, 2)), (q(1, 2), q(3, 4)), (q(3, 4), q(1, 2))] {
            let c = point(parent, &u, &v);
            for r in [q(1, 4), q(1, 2)] {
                let cut = ThroughCut {
                    contour: "d".into(),
                    operation_id: "d-op".into(),
                    entity: "c".into(),
                    centre: [quantized(c[0]), quantized(c[1])],
                    radius: r.clone(),
                };
                println!(
                    "{id} degrees {:?} at ({u},{v}) r {r}: {:?}",
                    parent.degrees,
                    through_cut(&body, &cut).map(|e| e.created.len())
                );
            }
        }
    }
}

#[test]
fn compact_band_selector_returns_smallest_certified_candidate() {
    let body = load(&spline_and_square_plate(1.0));
    let (feature, _) = wall_feature(&body, "sk-hole2-op");
    let selection = NativeCapSelection {
        wall_feature: feature,
        upper: true,
    };
    let operation = op("fillet", 1, 2);
    let before = body.clone();
    let selected = section_patches::edit_cap_compact_auto(&body, &selection, operation).unwrap();
    assert_eq!(body, before);
    assert_eq!(selected.selected_band, q(1, 8));
    assert_eq!(selected.attempts.len(), 2);
    assert_eq!(selected.attempts[0].band, q(1, 16));
    assert_eq!(selected.attempts[0].refusal, Some("native_cap_cell_folds"));
    assert_eq!(selected.attempts[1].band, selected.selected_band);
    assert_eq!(selected.attempts[1].refusal, None);

    let global = edit_cap(&body, &selection, operation).unwrap();
    for id in &selected.edit.edit.changed {
        let edited = selected
            .edit
            .edit
            .body
            .parents
            .iter()
            .find(|parent| &parent.id == id)
            .unwrap();
        let original = body.parents.iter().find(|parent| &parent.id == id).unwrap();
        let reference = global
            .body
            .parents
            .iter()
            .find(|parent| &parent.id == id)
            .unwrap();
        assert!(same_physical_boundary(
            &selected.edit.edit.body,
            edited,
            reference
        ));
        let (cells, equal) = isolated(
            original,
            edited,
            &selected.selected_band,
            selected.edit.banded[id],
        );
        assert!(cells > 0);
        assert_eq!(cells, equal, "{id}: map differs outside selected support");
    }
    assert_eq!(
        selected,
        section_patches::edit_cap_compact_auto(&body, &selection, operation).unwrap(),
        "band search and result must be deterministic"
    );

    let mut invalid = selection.clone();
    invalid.wall_feature = "missing-wall".into();
    let refusal = section_patches::edit_cap_compact_auto(&body, &invalid, operation).unwrap_err();
    assert_eq!(refusal.reason, "native_cap_unknown_wall");
    assert_eq!(refusal.attempts.len(), 1);
    assert_eq!(refusal.attempts[0].refusal, Some("native_cap_unknown_wall"));
    assert_eq!(body, before, "a near-miss refusal must be atomic");
}

#[test]
#[ignore = "T3 seeded rigid-motion and scale invariance campaign"]
fn compact_band_selector_is_invariant_on_fifty_seeded_poses() {
    let mut expected_band = None;
    for seed in 0..50 {
        let scale_quarters = 4 + (seed % 5) as i64;
        let scale = scale_quarters as f64 / 4.0;
        let turn = seed % 4;
        let translation = [
            ((seed * 7) % 19) as f64 - 9.0,
            ((seed * 11) % 17) as f64 - 8.0,
        ];
        let recipe = spline_and_square_plate_posed(scale, turn, translation);
        let body = load(&recipe);
        let (feature, _) = wall_feature(&body, "sk-hole2-op");
        let selection = NativeCapSelection {
            wall_feature: feature,
            upper: true,
        };
        let operation = op("fillet", i128::from(scale_quarters), 8);
        let before = body.clone();
        let selected = section_patches::edit_cap_compact_auto(&body, &selection, operation)
            .unwrap_or_else(|error| panic!("seed {seed}: {error:?}"));

        assert_eq!(body, before, "seed {seed}: input mutated");
        assert_eq!(selected.selected_band, q(1, 8), "seed {seed}: band changed");
        assert_eq!(
            selected.attempts.len(),
            2,
            "seed {seed}: search bound changed"
        );
        assert_eq!(selected.attempts[0].band, q(1, 16));
        assert_eq!(selected.attempts[0].refusal, Some("native_cap_cell_folds"));
        assert_eq!(selected.attempts[1].band, selected.selected_band);
        assert_eq!(selected.attempts[1].refusal, None);
        selected.edit.edit.body.validate_structure().unwrap();
        selected
            .edit
            .edit
            .body
            .validate_interface_orientation()
            .unwrap();

        for original in &body.parents {
            if !selected.edit.edit.changed.contains(&original.id) {
                assert_eq!(
                    selected.edit.edit.body.parent(&original.id).unwrap(),
                    original,
                    "seed {seed}: parent outside support changed"
                );
            }
        }

        for id in &selected.edit.edit.changed {
            let edited = selected
                .edit
                .edit
                .body
                .parents
                .iter()
                .find(|parent| &parent.id == id)
                .unwrap();
            let original = body.parents.iter().find(|parent| &parent.id == id).unwrap();
            let (cells, equal) = isolated(
                original,
                edited,
                &selected.selected_band,
                selected.edit.banded[id],
            );
            assert!(cells > 0, "seed {seed}, {id}: no isolated cells");
            assert_eq!(cells, equal, "seed {seed}, {id}: nonlocal map change");
        }
        if let Some(band) = &expected_band {
            assert_eq!(&selected.selected_band, band, "seed {seed}: not invariant");
        } else {
            expected_band = Some(selected.selected_band);
        }
    }
}
