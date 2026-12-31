use super::*;

// An independent rational polynomial on a unit cube, elevated by
// the moments of a binomial variable. Only the two tangent coordinates
// carry displacement. Window limits need not be knots.
fn patch(p: usize, axis: usize, upper: bool, a: f64, b: f64, scale: f64) -> Field {
    let clamped = || {
        let mut knots = vec![0.; p + 1];
        knots.extend(vec![1.; p + 1]);
        knots
    };
    let mut geometry = Vec::new();
    let mut displacement = Vec::new();
    for at in coordinates([p + 1; 3]) {
        let f = |i: usize, t: f64| {
            let x = i as f64 / p as f64;
            let sq = (i * i - i) as f64 / (p * (p - 1)) as f64;
            (1. + x, (sq - 2. * t * x + t * t) / (1. + x))
        };
        let [u, v] = tangent_axes(axis);
        let (s, x) = f(at[u], a);
        let (t, y) = f(at[v], b);
        let [i, j, k] = at.map(|i| scale * (i as f64 / p as f64 - 13.));
        geometry.push([i, j, k, s * t]);
        // f(u,v)=1-(u-a)^2/(2+2u)-(v-b)^2/(2+2v)
        let g = scale * (1. - 0.5 * (x + y));
        let mut d = [3. * g, -4. * g, 0.];
        d.rotate_left(axis);
        displacement.push(d);
    }
    Field {
        boundary: BoundaryMap::default(),
        parents: 1,
        singular_vertices: vec![],
        singular_rails: vec![],
        spans: 1,
        redundant_edges: false,
        free: 0,
        energy: 0.,
        volume: 1.,
        applied: [0.; 3],
        reaction: [0.; 3],
        reactions: Vec::new(),
        resultants: Vec::new(),
        residual: 0.,
        degrees: vec![[p; 3]],
        quadrature_orders: vec![p + 1],
        coefficients: vec![displacement],
        knots: vec![[clamped(), clamped(), clamped()]],
        geometry: vec![geometry],
        lame: [1., 1.],
        skin: vec![Window {
            axis,
            upper,
            parent: 0,
            region: 17,
            bounds: [[0.083, 0.847], [0.174, 0.958]],
        }],
    }
}

#[test]
fn rational_maximum_in_clipped_windows_across_directions_and_orders() -> Result<()> {
    let mut seed = 0x5c638_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as f64 / u32::MAX as f64
    };
    for trial in 0..60 {
        let (a, b) = (next(), next());
        let p = 3 + trial % 6;
        let axis = trial / 2 % 3;
        let upper = trial / 3 % 2 == 0;
        let scale = [0.00001, 7., 1000., 0.005, 1.][trial % 5];
        let f = patch(p, axis, upper, a, b, scale);
        let peak = f.exterior_displacement()?;
        assert!(peak.complete(), "{peak:?}");
        assert_eq!(peak.region, 17);
        let [[x, y], [z, w]] = f.skin[0].bounds;
        let (u, v) = (a.clamp(x, y), b.clamp(z, w));
        let exact =
            5. * scale * (1. - 0.5 * ((u - a).powi(2) / (1. + u) + (v - b).powi(2) / (1. + v)));
        assert!(peak.value <= exact + 2e-13 * scale);
        assert!(peak.upper_estimate >= exact - 2e-13 * scale);
        assert!(
            (peak.value - exact).abs() < exact * 2e-8,
            "{peak:?} {exact}"
        );
        assert_eq!(peak.uvw[axis], if upper { 1. } else { 0. });
        let [i, j] = tangent_axes(axis);
        assert!((x..=y).contains(&peak.uvw[i]));
        assert!((z..=w).contains(&peak.uvw[j]));
        let witness = f.sample(peak.parent, peak.uvw)?;
        assert_eq!(witness.position, peak.position);
        assert_eq!(witness.displacement, peak.displacement);
    }
    Ok(())
}

#[test]
fn exhaustion_invalid_weights_and_unresolved_trims_remain_visible() -> Result<()> {
    let mut f = patch(8, 0, true, 0.33, 0.64, 1.);
    let mut search = Search::default();
    search.observe(Panel::new(&f, f.skin[0], [0, 0])?)?;
    search.refine(0)?;
    assert!(search.remaining > 5. && search.best.unwrap().0 < 5.);
    assert!(!search.resolved(search.remaining));
    for d in &mut f.coefficients[0] {
        *d = [0.; 3];
    }
    let peak = f.exterior_displacement()?;
    assert_eq!(peak.value, 0.);
    assert!(peak.complete());
    f.geometry[0].iter_mut().for_each(|p| p[3] = 0.);
    assert!(f.exterior_displacement().is_err());
    assert!(portions(&f.knots[0][0], 8, [0.25, 0.25]).is_err());
    f.skin.clear();
    assert!(f.exterior_displacement().is_err());
    Ok(())
}

#[test]
fn displacement_on_a_singular_corner_does_not_invent_a_stress() -> Result<()> {
    let mut f = patch(3, 2, true, 1., 1., 1.);
    f.skin[0].bounds = [[0., 1.]; 2];
    f.singular_vertices.push((0, [1.; 3]));
    let peak = f.exterior_displacement()?;
    assert_eq!(peak.uvw, [1.; 3]);
    assert_eq!(peak.value, 5.);
    assert!(peak.complete());
    assert!(f.sample(peak.parent, peak.uvw).is_err());
    Ok(())
}
