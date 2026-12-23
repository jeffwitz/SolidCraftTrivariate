//! Independent correspondence checks, including a height edit for which
//! minimizing the knot count from scratch would silently change level.
use super::*;
use solidcraft_trivariate::section_patches::{
    quality::Failure,
    search::{EditError, Reject},
};

pub(super) fn scale_z(a: &NurbsBody, b: &NurbsBody, from: i64, to: i64) {
    assert_eq!(a.boundary_regions, b.boundary_regions);
    assert_eq!(a.interfaces, b.interfaces);
    assert_eq!(a.embedded_edges, b.embedded_edges);
    assert_eq!(a.parents.len(), b.parents.len());
    for (p, q) in a.parents.iter().zip(&b.parents) {
        assert_eq!(
            (&p.id, p.degrees, p.shape, &p.knots),
            (&q.id, q.degrees, q.shape, &q.knots)
        );
        assert_eq!(p.controls.len(), q.controls.len());
        for (c, d) in p.controls.iter().zip(&q.controls) {
            let [x, y, z, w] = c.map(i128::from);
            let [u, v, t, s] = d.map(i128::from);
            assert_eq!(
                (x * s, y * s, z * s * i128::from(to)),
                (u * w, v * w, t * w * i128::from(from))
            );
        }
    }
}

#[test]
fn fifty_retained_axial_partitions_and_copies() {
    let mut state = 0xa584_1429_u64;
    let mut shapes = std::collections::BTreeSet::new();
    let mut draw = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64
    };
    while shapes.len() < 50 {
        let x = 2 + draw() % 18;
        let y = x + 1 + draw() % 31;
        let z = 50 * x + 1 + draw() % (50 * x);
        if !shapes.insert((x, y, z)) {
            continue;
        }
        let stock = vec![[0, 0], [x, 0], [x, y], [0, y]];
        for motion in [ID, [3, 4, 5, 21, -45]] {
            let job = |h| recipe(&stock, &[], h, motion);
            let old = job(z);
            let s = plan_with_bridges(&old).unwrap();
            let token = &s.realization;
            let body = &s.refined.body;
            let saved = body.to_json();
            assert_eq!(
                (s.refined.report.level, s.refined.report.axial),
                (Level::B, 2)
            );
            let mut short = job(40 * x);
            reindex(&mut short, 1, false);
            let next = token.edit(&old, body, &short).unwrap();
            scale_z(body, &next.body, z, 40 * x);
            super::persistence::check_generated(&old, &short, job(100 * x + 1), body, &next.body);
            assert_eq!(
                (
                    next.report.level,
                    next.report.axial,
                    next.report.volume_ceiling
                ),
                (Level::B, 2, 20)
            );
            assert_eq!(token.edit(&short, &next.body, &old).unwrap(), s.refined);
            let limit = token.edit(&old, body, &job(100 * x)).unwrap();
            assert_eq!(limit.report.volume_ceiling, 50);
            assert_eq!(
                token.edit(&old, body, &job(100 * x + 1)),
                Err(EditError::Proof(Reject::Map(Failure::UncertifiedVolume {
                    parent: body.parents[0].id.clone(),
                    span: 0,
                })))
            );
            if shapes.len() == 1 {
                // The two edited definitions both have a fresh plan, but
                // neither may change the retained grid during this edit.
                assert_eq!(plan_with_bridges(&short).unwrap().refined.report.axial, 1);
                assert_eq!(
                    plan_with_bridges(&job(100 * x + 1))
                        .unwrap()
                        .refined
                        .report
                        .axial,
                    4
                );
            }
            assert_eq!(body.to_json(), saved);
        }
    }
}

#[test]
fn retained_host_cuts_survive_cyclic_edits_and_reject_stale_lineage() {
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let holes = [
        vec![[20, 24], [54, 16], [43, 47]],
        vec![[92, 17], [123, 16], [103, 43]],
        vec![[52, 78], [70, 51], [88, 74]],
    ];
    for motion in [ID, [3, 4, 5, -11, 53]] {
        let old = recipe(&stock, &holes, 23, motion);
        let s = plan_with_bridges(&old).unwrap();
        let token = &s.realization;
        let body = NurbsBody::from_json(&s.refined.body.to_json()).unwrap();
        let saved = body.to_json();
        assert_eq!(token.source(), Proposal::Host);
        let mut job = recipe(&stock, &holes, 24, motion);
        reindex(&mut job, 2, true);
        let next = token.edit(&old, &body, &job).unwrap();
        scale_z(&body, &next.body, 23, 24);
        assert_eq!(token.edit(&job, &next.body, &old).unwrap(), s.refined);
        next.body.export_step().unwrap();
        next.body.export_step_split_edges().unwrap();
        let mut stale = body.clone();
        stale.boundary_regions[0].lineage = Json::Null;
        assert_eq!(token.edit(&old, &stale, &job), Err(EditError::StaleBody));
        let mut stale = body.clone();
        stale.parents[0].controls[0][0] += 1;
        assert_eq!(token.edit(&old, &stale, &job), Err(EditError::StaleBody));
        let changed = parse(&job.to_string().replace("loop1-op", "replacement")).unwrap();
        assert_eq!(
            token.edit(&old, &body, &changed),
            Err(EditError::ChangedSection)
        );
        let mut shifted = holes.clone();
        shifted[0][0][0] += 1;
        assert_eq!(
            token.edit(&old, &body, &recipe(&stock, &shifted, 24, motion)),
            Err(EditError::ChangedSection)
        );
        assert_eq!(saved, body.to_json());
    }
}

#[test]
fn cyclic_bridge_replay_agrees_with_a_rigid_copy_and_round_trip() {
    let old = witness(PLATE, ID);
    let s = plan_with_bridges(&old).unwrap();
    let token = &s.realization;
    assert_eq!(token.source(), Proposal::Bridge);
    let mut moved = witness(PLATE, [3, 4, 5, -71, 29]);
    reindex(&mut moved, 1, true);
    let copy = token.edit(&old, &s.refined.body, &moved).unwrap();
    assert_eq!(copy, plan_with_bridges(&moved).unwrap().refined);
    assert_eq!(token.edit(&moved, &copy.body, &old).unwrap(), s.refined);
}
