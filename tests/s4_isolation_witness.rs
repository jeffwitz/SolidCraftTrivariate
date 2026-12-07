//! S4 isolation witness: does a native cap fillet leave a sub-box of an
//! edited parent whose map is still the original extrusion?
//!
//! On each Bézier cell of an edited parent the edited map `F` and the
//! original map `O` (the same parent before the edit, same parameters: the
//! edit only adds knots and elevates degrees, then changes controls in the
//! treatment span) are rational functions with positive denominators. If
//! `F - O` is non-zero at one point of a cell, it is not identically zero
//! there, so its zero set has empty interior in that cell: no sub-box of
//! positive volume inside the cell, whatever knots are inserted, carries
//! the original map. The witness evaluates both maps exactly at the centre
//! of every cell.

use solidcraft_trivariate::constraint_system::Ratio;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::nurbs_volume::NurbsVolume;
use solidcraft_trivariate::section_patches::{self, edit_cap, NativeCapSelection};

#[path = "references/s4_plates.rs"]
mod plates;
use plates::{spline_and_square_plate, wall_feature};

fn mid(a: Ratio, b: Ratio) -> Ratio {
    Ratio::new(
        a.numerator() * b.denominator() + b.numerator() * a.denominator(),
        2 * a.denominator() * b.denominator(),
    )
    .unwrap()
}

/// Distinct knot values (span breaks) along one axis.
fn breaks(v: &NurbsVolume, axis: usize) -> Vec<Ratio> {
    let mut out: Vec<Ratio> = Vec::new();
    for &k in &v.knots[axis] {
        if out.last().map_or(true, |l| l.cmp_value(&k).is_ne()) {
            out.push(k);
        }
    }
    out
}

/// Per w span of the edited parent: (cells, cells whose centre moved, the
/// largest displacement at a centre).
fn moved_cells(original: &NurbsVolume, edited: &NurbsVolume) -> Vec<(usize, usize, f64)> {
    let [bu, bv, bw] = [0, 1, 2].map(|a| breaks(edited, a));
    let mut rows = Vec::new();
    for w in bw.windows(2) {
        let (mut cells, mut moved, mut largest) = (0, 0, 0.0f64);
        for u in bu.windows(2) {
            for v in bv.windows(2) {
                let at = [mid(u[0], u[1]), mid(v[0], v[1]), mid(w[0], w[1])];
                let f = edited.evaluate(at).unwrap().point;
                let o = original.evaluate(at).unwrap().point;
                cells += 1;
                if f != o {
                    moved += 1;
                    let d: f64 = (0..3)
                        .map(|c| {
                            use num_traits::ToPrimitive;
                            (&f[c] - &o[c]).to_f64().unwrap().powi(2)
                        })
                        .sum();
                    largest = largest.max(d.sqrt());
                }
            }
        }
        rows.push((cells, moved, largest));
    }
    rows
}

fn fillet(radius: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: radius,
            denominator: 1,
        },
    }
}

/// Witness on the real parents of a plate with a spline hole after a native
/// fillet of the hole's top edge: in every edited parent, every Bézier cell
/// of the treatment span is moved (so no knot insertion isolates a sub-box
/// with the original extrusion map there), every cell below it keeps the
/// original map, and the parents of the other contour are byte-identical.
#[test]
fn cap_fillet_moves_every_cell_of_the_treatment_span() {
    for k in [1.0, 2.0] {
        let recipe = spline_and_square_plate(k);
        let body = NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json())
            .unwrap();
        let (feature, spline_parents) = wall_feature(&body, "sk-hole1-op");
        let (_, square_parents) = wall_feature(&body, "sk-hole2-op");
        let selection = NativeCapSelection {
            wall_feature: feature,
            upper: true,
        };
        let edit = edit_cap(&body, &selection, fillet(k as i128)).unwrap();
        println!(
            "k={k}: {} parents, spline ring {spline_parents:?}, square ring {square_parents:?}, edited {:?}",
            body.parents.len(),
            edit.changed
        );
        assert!(!edit.changed.is_empty());
        for (after, before) in edit.body.parents.iter().zip(&body.parents) {
            if !edit.changed.contains(&after.id) {
                assert_eq!(after, before, "{} untouched", after.id);
                continue;
            }
            assert!(
                !square_parents.contains(&after.id),
                "{} is on the other contour",
                after.id
            );
            let rows = moved_cells(before, after);
            println!(
                "  {} degrees {:?}: per w span (cells, moved, max |F-O|) {rows:?}",
                after.id, after.degrees
            );
            // Upper cap: the treatment span is the last w span.
            let (top, rest) = rows.split_last().unwrap();
            assert_eq!(
                top.1, top.0,
                "{}: a cell of the treatment span keeps the original map",
                after.id
            );
            assert!(
                rest.iter().all(|r| r.1 == 0),
                "{}: a cell below the treatment moved",
                after.id
            );
        }
    }
}
