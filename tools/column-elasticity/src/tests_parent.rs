//! Independent uniaxial solution on partial, reversed or transposed joins.
mod body_force;
mod surface_loads;
mod whole;
use super::tests::stepped;
use super::*;
use parents::{solve, Problem};
use solidcraft_trivariate::{constraint_system::Ratio, exact::bezier::multiply_linear};

fn pair(d: [i128; 3], turn: bool, offset: i128, swap: bool, gauge: bool) -> WideNurbsBody {
    let mut b = stepped(d, turn, offset);
    let p = &mut b.parents[1];
    if swap {
        // New parameters (u,w,1-v) preserve orientation.
        let old = p.controls.clone();
        for u in 0..2 {
            for v in 0..2 {
                for w in 0..2 {
                    p.controls[4 * u + 2 * w + 1 - v] = old[4 * u + 2 * v + w];
                }
            }
        }
        b.interfaces[0].orientation.swap = true;
        b.interfaces[0].orientation.flip_first = false;
        for f in &mut b.boundary_regions {
            let r = &mut f.region;
            if r.parent_id == p.id && r.axis != 0 {
                if r.axis == 1 {
                    r.upper = !r.upper
                }
                r.axis = 3 - r.axis;
            }
        }
    }
    if gauge {
        let mut net = vec![];
        for line in p.controls.chunks(2) {
            let h: Vec<_> = line.iter().map(|h| h.map(int)).collect();
            for point in multiply_linear(&h, &int(2), &int(4)).unwrap() {
                net.push(point.map(|x| {
                    assert!(x.is_integer());
                    x.to_integer().to_i128().unwrap()
                }))
            }
        }
        let knot = |n| Ratio::new(n, 1).unwrap();
        p.degrees[2] = 2;
        p.shape[2] = 3;
        p.knots[2] = vec![knot(0), knot(0), knot(0), knot(1), knot(1), knot(1)];
        p.controls = net;
    }
    b
}

fn pressure(b: &WideNurbsBody, swap: bool, spacing: f64) -> Problem {
    let faces = |upper| {
        b.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                let second = f.region.parent_id == b.parents[1].id;
                let axis = if second && swap { 2 } else { 1 };
                (f.region.axis == axis && f.region.upper == (upper ^ (second && !swap)))
                    .then_some(i)
            })
            .collect()
    };
    Problem {
        fixed: faces(false),
        loaded: faces(true),
        pressure: 3.,
        young: 60000.,
        poisson: 0.,
        spacing,
        depth: 0,
        order: 8,
    }
}

#[test]
fn parent_generated_compression() -> Result<()> {
    let mut seed = 20261227u32;
    for i in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 9 + 2)
        });
        let swap = i % 2 == 0;
        for (scale, turn, offset) in [(1, false, 0), (3, true, -17)] {
            let d = dims.map(|x| x * scale);
            let b = pair(d, turn, offset, swap, i % 3 == 0);
            let before = b.to_json();
            let p = pressure(&b, swap, 30. * scale as f64);
            let f = solve(&b, &p)?;
            let [a, width, c] = d.map(|x| x as f64);
            let area = 3. * a * c;
            let vol = area * width;
            assert_eq!(f.parents, 2);
            assert!((f.volume / vol - 1.).abs() < 1e-10);
            assert!((2. * f.energy * p.young / (vol * p.pressure.powi(2)) - 1.).abs() < 1e-9);
            let axis = usize::from(!turn);
            let sign = if turn { -1. } else { 1. };
            assert!((f.reaction[axis] - sign * area * p.pressure).abs() < 1e-8);
            for j in 0..2 {
                let s = f.sample(j, [0.31, 0.43, 0.63])?;
                let distance = s.position[axis]
                    - if turn {
                        offset as f64
                    } else {
                        -(offset as f64)
                    };
                assert!((s.displacement[axis] + distance * p.pressure / p.young).abs() < 1e-10);
                for k in 0..3 {
                    for l in 0..3 {
                        let expected = if k == axis && l == axis {
                            -p.pressure
                        } else {
                            0.
                        };
                        assert!((s.stress[k][l] - expected).abs() < 1e-8)
                    }
                }
            }
            assert_eq!(b.to_json(), before);
        }
    }
    Ok(())
}

#[test]
fn parent_invalid_requests() -> Result<()> {
    let b = pair([2, 4, 3], false, 0, true, true);
    let snapshot = b.to_json();
    let mut p = pressure(&b, true, 8.);
    p.fixed.insert(*p.loaded.first().unwrap());
    assert!(solve(&b, &p).is_err());
    let mut p = pressure(&b, true, 0.);
    assert!(solve(&b, &p).is_err());
    p.spacing = 5.;
    p.loaded.insert(b.boundary_regions.len());
    assert!(solve(&b, &p).is_err());
    let mut bad = b.clone();
    bad.interfaces[0].orientation.flip_first = true;
    assert!(solve(&bad, &pressure(&b, true, 8.)).is_err());
    assert_eq!(b.to_json(), snapshot);
    Ok(())
}

#[test]
fn parent_seams_partial_clamp_and_non_affine_continuity() -> Result<()> {
    for swap in [false, true] {
        let mut b = pair([4, 3, 2], false, 0, swap, true);
        let mut p = pressure(&b, swap, 5.);
        p.poisson = 0.28;
        p.depth = 1;
        let f = solve(&b, &p)?;
        let first = *p.fixed.first().unwrap();
        let mut half = b.boundary_regions[first].clone();
        let middle = Ratio::new(1, 3)?;
        half.region.domain[0][0] = middle;
        b.boundary_regions[first].region.domain[0][1] = middle;
        p.fixed.insert(b.boundary_regions.len());
        b.boundary_regions.push(half);
        let same = solve(&b, &p)?;
        assert_eq!(f.knots(), same.knots());
        assert_eq!(f.free, same.free);
        assert!((f.energy / same.energy - 1.).abs() < 1e-10);
        // Release one piece. The essential condition must stop at its edge.
        p.fixed.remove(&first);
        let changed = solve(&b, &p)?;
        assert!(changed.energy > f.energy);
        assert!(changed
            .sample(0, [0.65, 0., 0.33])?
            .displacement
            .iter()
            .all(|u| u.abs() < 1e-12));
        assert!(changed.sample(0, [0.1, 0., 0.33])?.displacement[1].abs() > 1e-9);
        for y in [0., 0.13, 0.37, 0.92, 1.] {
            for z in [0.07, 0.33, 0.63, 0.997] {
                let left = changed.sample(0, [1., y, z / 2.])?;
                let right = changed.sample(1, if swap { [1., z, y] } else { [1., 1. - y, z] })?;
                for k in 0..3 {
                    assert!((left.position[k] - right.position[k]).abs() < 1e-10);
                    assert!((left.displacement[k] - right.displacement[k]).abs() < 1e-12);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn parent_arbitrary_frame_and_bivariate_weights() -> Result<()> {
    let mut b = pair([3, 5, 4], false, 0, false, false);
    // Multiply the shorter volume by 1+v*w/4. The weights on this
    // interface do not factor into a product of two curves.
    let a = &mut b.parents[1];
    let net: Vec<_> = a.controls.iter().map(|h| h.map(int)).collect();
    let mut terms = vec![];
    for extra in [false, true] {
        let (mut dim, mut h) = (a.shape, net.clone());
        for axis in [1, 2] {
            (dim, h) =
                solidcraft_trivariate::exact::spline_tensor::map_axis(dim, &h, axis, |line| {
                    if !extra {
                        return Ok(solidcraft_trivariate::exact::bezier::elevate(line, 2).unwrap());
                    }
                    let mut out = multiply_linear(line, &int(1), &int(2)).unwrap();
                    for (u, v) in out
                        .iter_mut()
                        .zip(solidcraft_trivariate::exact::bezier::elevate(line, 2).unwrap())
                    {
                        for j in 0..4 {
                            u[j] -= &v[j];
                        }
                    }
                    Ok(out)
                })
                .unwrap();
        }
        terms.push(h)
    }
    a.controls = terms[0]
        .iter()
        .zip(&terms[1])
        .map(|(h, g)| {
            std::array::from_fn(|i| (&h[i] * int(4) + &g[i]).to_integer().to_i128().unwrap())
        })
        .collect();
    let knot = |n| Ratio::new(n, 1).unwrap();
    for axis in [1, 2] {
        a.shape[axis] = 3;
        a.degrees[axis] = 2;
        a.knots[axis] = vec![knot(0), knot(0), knot(0), knot(1), knot(1), knot(1)];
    }
    let p = pressure(&b, false, 10.);
    let base = solve(&b, &p)?;
    for v in &mut b.parents {
        for h in &mut v.controls {
            let [x, y, z, w] = *h;
            *h = [5 * x, 3 * y - 4 * z, 4 * y + 3 * z, 5 * w];
        }
    }
    let turned = solve(&b, &p)?;
    assert!((base.energy / turned.energy - 1.).abs() < 1e-10);
    assert!((turned.reaction[2] - 3. * 3. * 4. * 3. * 0.8).abs() < 1e-8);
    assert!((turned.sample(1, [0.22, 0.67, 0.28])?.stress[1][2] + 3. * 0.6 * 0.8).abs() < 1e-8);
    Ok(())
}

#[test]
fn parent_refuses_unrestrained_component() -> Result<()> {
    let mut b = pair([3, 5, 2], false, 0, false, false);
    let p = pressure(&b, false, 8.);
    let mut island = b.parents[0].clone();
    island.id = "disconnected".into();
    for h in &mut island.controls {
        h[1] += 20 * h[3]
    }
    for axis in 0..3 {
        for upper in [false, true] {
            let mut face = b.boundary_regions[0].clone();
            face.region =
                solidcraft_trivariate::nurbs_interface::BoundaryRegion::whole(&island, axis, upper)
                    .map_err(|e| format!("{e:?}"))?;
            b.boundary_regions.push(face);
        }
    }
    b.parents.push(island);
    b.validate_structure()?;
    assert_eq!(
        solve(&b, &p).err().unwrap().to_string(),
        "unrestrained parent component"
    );
    Ok(())
}

fn check_mixed_degree(
    degree: usize,
    d: [i128; 3],
    turn: bool,
    offset: i128,
    swap: bool,
    axis: usize,
) -> Result<()> {
    let mut b = pair(d, turn, offset, swap, true);
    b.parents[0] = b.parents[0].elevate_degree(axis, degree).unwrap();
    b.parents[1] = b.parents[1].elevate_degree((axis + 1) % 3, 5).unwrap();
    let before = b.to_json();
    let mut p = pressure(&b, swap, 30.);
    p.order = 8;
    let f = solve(&b, &p)?;
    assert_eq!(f.quadrature_orders(), &[8.max(degree + 1), 8]);
    assert_eq!(f.degrees()[0][axis], degree);
    assert_eq!(f.degrees()[1][(axis + 1) % 3], 5);
    let [a, width, c] = d.map(|x| x as f64);
    let vol = 3. * a * c * width;
    assert!((f.volume / vol - 1.).abs() < 1e-10);
    assert!((2. * f.energy * p.young / (vol * p.pressure.powi(2)) - 1.).abs() < 1e-9);
    for j in 0..2 {
        let s = f.sample(j, [0.31, 0.43, 0.63])?;
        let i = usize::from(!turn);
        assert!(
            (s.stress[i][i] + p.pressure).abs() < 1e-8,
            "stress {:?} on {j}",
            s.stress
        );
    }
    assert_eq!(b.to_json(), before);
    Ok(())
}

#[test]
fn parent_mixed_degree() -> Result<()> {
    check_mixed_degree(4, [2, 4, 3], false, 0, false, 2)?;
    check_mixed_degree(4, [6, 12, 9], true, -17, true, 1)?;
    let mut b = pair([2, 4, 3], false, 0, false, false);
    b.parents[0] = b.parents[0].elevate_degree(0, 9).unwrap();
    let before = b.to_json();
    assert!(solve(&b, &pressure(&b, false, 8.)).is_err());
    assert!(parents::Geometry::new(&b, 8).is_err());
    assert_eq!(b.to_json(), before);
    Ok(())
}
#[test]
fn parent_generated_mixed_degree() -> Result<()> {
    let mut seed = 20261228u32;
    for i in 0..50 {
        let d = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 9 + 2)
        });
        check_mixed_degree(4, d, i % 2 == 0, i as i128 - 23, i % 3 != 0, i % 3)?;
    }
    Ok(())
}

#[test]
fn parent_degree_eight_with_mixed_traces() -> Result<()> {
    let mut seed = 0x65fe21_u32;
    for i in 0..50 {
        let d = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 9 + 2)
        });
        check_mixed_degree(8, d, i % 2 == 0, i as i128 - 23, i % 3 != 0, i % 3)?;
    }
    Ok(())
}

#[test]
fn parent_seams_in_both_tangents_are_local_and_verified() -> Result<()> {
    use crate::host::split_windows;
    let mut state = 0x5ca1ab1eu32;
    for job in 0..50 {
        let dims = std::array::from_fn(|_| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            1 + i128::from(state % 17)
        });
        for (s, rotate, offset) in [(1, false, 0), (3, true, -29)] {
            let d = dims.map(|x| x * s);
            let mut b = pair(d, rotate, offset, true, false);
            let face = b
                .boundary_regions
                .iter()
                .position(|f| {
                    f.region.parent_id == b.parents[0].id && f.region.axis == 2 && f.region.upper
                })
                .unwrap();
            let r = &b.boundary_regions[face].region;
            let surface = parents::Geometry::new(&b, 4)?;
            let [x, y, z] = d.map(|w| w as f64);
            let o = offset as f64;
            let point = |u: f64, v: f64| {
                let (x, y) = (x * u, y * v);
                let (x, y) = if rotate { (-y, x) } else { (x, y) };
                [x + o, y - o, 2. * z + o]
            };
            let station = |p: &[[f64; 3]]| surface.seam_station(0, r, p, 1e-8);
            let k = 1 + (job % 15) as i128;
            let t = k as f64 / 16.;
            let cut = Ratio::new(k, 16)?;
            let v = [0., 0.25, 0.5, 0.625, 1.];
            assert_eq!(station(&v.map(|u| point(t, u))), Some((0, cut)));
            assert_eq!(station(&v.map(|u| point(u, t))), Some((1, cut)));
            assert_eq!(station(&v.map(|u| point(u, 1. - u))), None);
            assert_eq!(station(&v.map(|u| point(1., u))), None);
            assert_eq!(station(&v.map(|_| point(t, t))), None);
            assert_eq!(
                station(&v.map(|u| {
                    let mut p = point(u, t);
                    p[2] += z;
                    p
                })),
                None
            );

            let before = b.to_json();
            if job == 0 {
                let crowded = (1..514)
                    .map(|i| Ratio::new(i, 514))
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                assert_eq!(
                    split_windows(
                        &mut b,
                        [((face, 0), crowded.clone()), ((face, 1), crowded)].into()
                    )
                    .unwrap_err(),
                    "boundary window budget"
                );
                assert_eq!(before, b.to_json());
            }
            assert!(split_windows(
                &mut b,
                [((face, 0), vec![cut]), ((face, 1), vec![Ratio::one()])].into()
            )
            .is_err());
            assert_eq!(before, b.to_json());
            split_windows(
                &mut b,
                [((face, 0), vec![cut, cut]), ((face, 1), vec![cut])].into(),
            )?;
            let divided = parents::Geometry::new(&b, 4)?;
            for (i, w) in [t * t, t * (1. - t), t * (1. - t), (1. - t) * (1. - t)]
                .into_iter()
                .enumerate()
            {
                assert!((divided.faces[face + i].area / (x * y) - w).abs() < 1e-12);
            }
        }
    }
    Ok(())
}

fn thin_neighbor(length: i128, width: i128, turn: bool, offset: i128) -> Result<()> {
    // The thin parent meets only the lower half of its neighbor.
    let mut b = stepped([length, length, length / 2], turn, offset);
    let axis = usize::from(turn);
    let origin = if turn { -offset } else { offset };
    for h in &mut b.parents[1].controls {
        if h[axis] == (origin + 2 * length) * h[3] {
            h[axis] = (origin + length + width) * h[3];
        }
    }
    let before = b.to_json();
    let p = pressure(&b, false, 3. * length as f64);
    let f = solve(&b, &p)?;
    // With nu=0, uniform uniaxial compression is exact for every width.
    let area = ((2 * length + width) * (length / 2)) as f64;
    let force = area * p.pressure;
    let energy = force * p.pressure * length as f64 / (2. * p.young);
    assert!((f.energy / energy - 1.).abs() < 1e-8);
    assert!(f.residual <= 1e-8);
    let direction = if turn { [-1., 0., 0.] } else { [0., 1., 0.] };
    for (d, expected) in direction.into_iter().enumerate() {
        assert!((f.reaction[d] / force - expected).abs() < 1e-8);
        assert!((f.applied[d] / force + expected).abs() < 1e-10);
    }
    assert_eq!(b.to_json(), before);
    Ok(())
}

#[test]
fn parent_thin_neighbor_keeps_rigid_modes() -> Result<()> {
    let mut seed = 0x5774_bef0_u32;
    for _ in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let width = i128::from(seed % 19 + 1);
        let length = width << (10 + (seed >> 8) % 11);
        thin_neighbor(length, width, false, 0)?;
        thin_neighbor(3 * length, 3 * width, true, 31 * width)?;
    }
    // Previously failed the reaction gate after direct accumulation.
    for (scale, turn) in [(1, false), (3, true)] {
        thin_neighbor(scale << 26, scale, turn, 0)?;
    }
    Ok(())
}
