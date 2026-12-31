//! Eliminate an impossible placement before exploring any interior layouts.
//! Clamped straight sides meeting at a turn force a physical control vertex
//! in this section builder. A station merely dividing a side need not do so.
use super::*;
use crate::exact::{section_bound::STORAGE_WIDE, vector::encode_controls};

// Project one mandatory row onto X,Y,W. Every integer representative with
// positive weight is an integer multiple of the primitive one. Including a
// nonzero height or more controls can only keep this scale or increase it.
fn fits([x, y]: P) -> bool {
    encode_controls::<i128>(&[[x, y, Q::zero(), Q::one()]], [0; 3]).is_ok()
}

// Closing the homogeneous gauge can multiply one linear side by a
// positive linear factor. Its middle pole then lies strictly inside the
// segment. The weights are positive by consistent_gauge. In both cases
// control projections increase strictly from the first end to the last.
fn segment(s: &Span) -> Option<[P; 2]> {
    match s.controls.as_slice() {
        [_, _] => Some(ends(s)),
        [_, m, _] => {
            let [a, b] = ends(s);
            let p = affine(m);
            (p != a && p != b && planar::on_segment(&a, &b, &p)).then_some([a, b])
        }
        _ => None,
    }
}

fn turns(spans: &[Span], frame: &Frame) -> Result<()> {
    for (s, t) in spans.iter().zip(spans.iter().cycle().skip(1)) {
        let (Some([a, p]), Some([q, b])) = (segment(s), segment(t)) else {
            continue;
        };
        if p != q || planar::orient(&a, &p, &b).is_zero() {
            continue;
        }
        let why = |space: &str| {
            format!(
                "{STORAGE_WIDE} at mandatory turn between {} and {} ({space}, signed 128-bit)",
                s.entity_id, t.entity_id
            )
        };
        // Both nets are materialized by join_planned followed by restore_world.
        if !fits(q) {
            return Err(why("section"));
        }
        if !fits([0, 1].map(|i| &frame.origin[i] + &p[i] * &frame.unit)) {
            return Err(why("physical"));
        }
    }
    Ok(())
}

pub(super) fn screen(columns: &[Column], frame: &Frame) -> Result<()> {
    for (i, column) in columns.iter().enumerate() {
        let sketch = &column.sketch;
        for path in
            std::iter::once(&sketch.outer).chain(sketch.operations.iter().map(|o| &o.contour))
        {
            turns(&path.spans, frame).map_err(|why| format!("column {i}: {why}"))?;
        }
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    fn seg(label: &str, a: &P, b: &P) -> Span {
        Span {
            entity_id: label.into(),
            // Different gauges at the ends. Project before comparing.
            controls: [a, b]
                .into_iter()
                .zip([q(3), q(7)])
                .map(|(p, w)| [&p[0] * &w, &p[1] * &w, w])
                .collect(),
            source: None,
            exact_line: false,
            corner_profile: false,
        }
    }

    fn path(p: P) -> Loop {
        let a = [q(3), q(1)];
        let b = [q(1), q(3)];
        Loop {
            recipe_id: "rim".into(),
            spans: vec![seg("out", &p, &a), seg("cross", &a, &b), seg("in", &b, &p)],
        }
    }

    fn frame() -> Frame {
        Frame {
            origin: Default::default(),
            unit: Q::one(),
        }
    }

    #[test]
    fn signed_endpoints_are_inclusive_and_joint_denominators_matter() {
        for n in [i128::MIN, i128::MAX] {
            assert!(fits([Q::from_integer(n.into()), q(0)]));
        }
        let limit = BigInt::one() << 127usize;
        assert!(!fits([Q::from_integer(-&limit - 1), q(0)]));
        assert!(!fits([Q::from_integer(limit.clone()), q(0)]));
        assert!(!fits([Q::new(1.into(), limit), q(0)]));
        let p = [
            Q::new(1.into(), BigInt::one() << 67usize),
            Q::new(1.into(), BigInt::one() + (BigInt::one() << 65usize)),
        ];
        for x in &p {
            assert!(fits([x.clone(), q(0)]));
        }
        // The odd and power-of-two denominators are coprime. The closing
        // turn, in a hole, needs their product even if the height is zero.
        let z = [q(0), q(1)];
        let column = Column {
            sketch: Sketch {
                base_operation_id: "outside".into(),
                outer: path([q(-7), q(-2)]),
                operations: vec![Operation {
                    operation_id: "inside".into(),
                    add: false,
                    contour: path(p),
                    z: z.clone(),
                }],
                height: Q::one(),
            },
            z,
            caps: Default::default(),
        };
        let why = screen(&[column], &frame()).unwrap_err();
        assert!(
            why.contains("mandatory turn between in and out (section"),
            "{why}"
        );
    }

    #[test]
    fn only_a_required_vertex_of_two_straight_sides_can_eliminate_a_placement() {
        let tiny = Q::new(1.into(), BigInt::one() << 152usize);
        let p = [tiny, q(0)];
        let a = [q(-1), q(0)];
        let b = [q(1), q(0)];
        let mut spans = [seg("a", &a, &p), seg("b", &p, &b)];
        assert!(turns(&spans, &frame()).is_ok());
        spans[1] = seg("b", &p, &[q(0), q(1)]);
        assert!(turns(&spans, &frame()).is_err());
        for i in [0, 1] {
            let mut seam = spans.clone();
            seam[i].controls =
                crate::exact::bezier::multiply_linear(&seam[i].controls, &q(2), &q(5)).unwrap();
            assert!(turns(&seam, &frame()).is_err());
            // A collinear pole outside the endpoint interval does not
            // prove a monotone segment.
            seam[0].controls.insert(1, [q(3), q(0), q(1)]);
            assert!(turns(&seam, &frame()).is_ok());
        }
        spans[1].controls.insert(1, [q(1), q(1), q(1)]);
        assert!(turns(&spans, &frame()).is_ok());
        spans[1] = seg("b", &[q(0), q(0)], &[q(0), q(1)]);
        assert!(turns(&spans, &frame()).is_ok());
    }

    #[test]
    fn no_false_rejection_at_regular_transformed_turns_and_separate_world_limit() {
        let mut seed = 0xc13e_7a6d_u32;
        for _ in 0..50 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            // The common odd denominator lies strictly between 2^119 and
            // 2^120. A small integer translation and scale always fit.
            let d = (BigInt::one() << 119usize) + BigInt::from(seed | 1);
            let x = Q::new(1.into(), d);
            let y = &x * q(i64::from(seed % 19));
            for (p, s) in [
                ([x.clone(), y.clone()], 1),
                ([-&y, x.clone()], 3),
                ([-&x, -&y], 7),
            ] {
                let mut rim = path(p);
                rim.spans = crate::curved_skeleton::consistent_gauge(rim.spans).unwrap();
                assert!(rim.spans.iter().any(|s| s.controls.len() == 3));
                let mut world = Frame {
                    origin: [q(8), q(-9), q(1)],
                    unit: q(s),
                };
                turns(&rim.spans, &world).unwrap();
                // One coordinate has numerator +/-1 before placement.
                // Its denominator cannot shrink enough to absorb this shift.
                world.origin = [q(4096), q(4096), q(0)];
                let why = turns(&rim.spans, &world).unwrap_err();
                assert!(why.contains("physical"), "{why}");
            }
        }
    }
}
