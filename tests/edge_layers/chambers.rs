//! Both material senses of a re-entrant or protruding orthogonal chamber.
//! The oracle is the intersection volume of half-spaces, independent of
//! the topology of the temporary parents or their interior controls.
use super::*;
use solidcraft_trivariate::{
    exact::bezier::Q,
    section_patches::{floor_history::FloorRound, solidcraft_columns::Construction},
};

fn sharp(input: &str) -> (WideNurbsBody, FloorRound) {
    let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
    (Construction::plan(&prefix).unwrap().build().unwrap(), edit)
}

fn q(n: i128) -> Q {
    Q::from_integer(n.into())
}

#[test]
fn eight_meeting_bands_preserve_the_signed_intersection_volume() {
    let mut seed = 0x44f09c3_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for (input, sign) in [
        (
            include_str!("../regressions/edge_layers/cut_chamfer_mixed_4.export.json"),
            -1,
        ),
        (
            include_str!("../regressions/edge_layers/join_chamfer_mixed_4.export.json"),
            1,
        ),
    ] {
        let (original, edit) = sharp(input);
        let before = original.clone();
        let view = SharpView::from_body(&original, 512).unwrap();
        let edges: Vec<_> = view
            .turns
            .iter()
            .filter_map(|(&e, &turn)| {
                let on_body = turn == Turn::Convex && e.iter().any(|&v| view.points[v][2] > q(6));
                (if sign > 0 {
                    on_body
                } else {
                    turn == Turn::Reentrant
                })
                .then_some(e)
            })
            .collect();
        assert_eq!(edges.len(), 8);
        let check = |body: &WideNurbsBody, scale: i128, r: Q| {
            let volume = q(88 * 62 * 18 + sign * 38 * 27 * 10) * q(scale.pow(3));
            let length = q((2 * (38 + 27) + 4 * 10) * scale);
            // At each corner, the union of the three triangular wedges
            // has volume 3r³/4, half the sum of their individual volumes.
            let removed = length * &r * &r / q(2) - q(3) * r.pow(3);
            assert_eq!(planar_volume::volume(body), volume - q(sign) * removed);
        };
        let fitted = edit.analysis_layers(&original, 512).unwrap();
        check(&fitted.body, 1, q(3) / q(2));
        for n in 0..25 {
            let s = 1 + next() % 10;
            let model = moved(original.clone(), s, next() % 201 - 100, n);
            let d = s * (1 + next() % 4);
            let candidate = fit(
                &model,
                &edges,
                Finish::Bevel,
                Ratio::new(d, 2).unwrap(),
                512,
            )
            .unwrap();
            assert!(candidate.singular_vertices.is_empty());
            check(&candidate.body, s, q(d) / q(2));
        }
        assert!(fit(
            &original,
            &edges,
            Finish::Bevel,
            Ratio::new(12, 1).unwrap(),
            512
        )
        .is_err());
        assert!(edit.analysis_layers(&original, 4).is_err());
        assert_eq!(original, before);
    }
}

#[test]
fn mixed_round_joints_cover_every_original_rail_on_both_sides() {
    for (input, degree) in [
        (
            include_str!("../regressions/edge_layers/cut_fillet_mixed_2.export.json"),
            5,
        ),
        (
            include_str!("../regressions/edge_layers/join_fillet_mixed_2.export.json"),
            4,
        ),
    ] {
        let (b, edit) = sharp(input);
        let view = edit.analysis_layers(&b, 512).unwrap();
        let edges = view
            .origins
            .iter()
            .filter_map(|(_, e)| *e)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(edges.len(), 4);
        assert!(view.singular_vertices.is_empty());
        assert!(!view.corners.is_empty());
        // The chord endpoints have denominators independent of the centre
        // and radius. A truncated chart axis silently loses spherical faces.
        let step = view.body.export_step_wide().unwrap();
        let patches = step.matches("SPHERICAL_SURFACE").count();
        assert!(patches > 0);
        // A radial ruling to the bilinear exterior adds one degree
        // only on that side. The solid octant itself stays quartic.
        assert_eq!(
            view.body.parents.iter().flat_map(|p| p.degrees).max(),
            Some(degree)
        );
        let next = fit(
            &moved(b, 2, 17, 1),
            &edges.into_iter().collect::<Vec<_>>(),
            Finish::Round,
            Ratio::new(3, 1).unwrap(),
            512,
        )
        .unwrap();
        assert_eq!(next.corners.len(), view.corners.len());
        assert_eq!(
            next.body
                .export_step_wide()
                .unwrap()
                .matches("SPHERICAL_SURFACE")
                .count(),
            patches
        );
        assert_eq!(next.body.interfaces.len(), view.body.interfaces.len());
    }
}
