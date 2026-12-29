use super::*;
use std::collections::BTreeSet;

#[test]
fn planar_regions_meet_along_edges_not_just_vertices() {
    // Split a selected side into a four-window cross. All other sides
    // share at most a crease with a selected window.
    let mut seed = 0x4bdd528c_u64;
    let mut draw = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) % m
    };
    let original = body(BOX);
    for j in 0..52 {
        let mut b = original.clone();
        let k = draw(6) as usize;
        let f = b.boundary_regions.remove(k);
        let mut split = || {
            let at = Ratio::new(1 + draw(29) as i128, 31).unwrap();
            [[Ratio::zero(), at], [at, Ratio::new(1, 1).unwrap()]]
        };
        let (u, v) = (split(), split());
        let index = b.boundary_regions.len();
        for a in u {
            for z in v {
                let mut piece = f.clone();
                piece.region.domain = [a, z];
                b.boundary_regions.push(piece);
            }
        }
        let b = moved(b, 1 + i128::from(draw(9)), i128::from(draw(241)) - 120, j);
        let expected =
            BTreeSet::from([[0, 1], [0, 2], [1, 3], [2, 3]].map(|pair| pair.map(|x| x + index)));
        let old = b.clone();
        assert_eq!(b.planar_boundary_links().unwrap(), expected);
        assert_eq!(b, old);
        let mut broken = b;
        broken.boundary_regions.pop();
        let before = broken.clone();
        assert!(broken.planar_boundary_links().is_err());
        assert_eq!(broken, before);
    }
}

#[test]
fn one_sided_split_has_no_link_on_a_saddle() {
    let mut b = body(BOX);
    let mut extra = b.boundary_regions[0].clone();
    let t = Ratio::new(3, 7).unwrap();
    b.boundary_regions[0].region.domain[1][1] = t;
    extra.region.domain[1][0] = t;
    b.boundary_regions.push(extra);
    assert_eq!(b.planar_boundary_links().unwrap(), BTreeSet::from([[0, 6]]));
    // Both patches still share their seam and can have nearly identical normals.
    for q in &mut b.parents[0].controls {
        for x in &mut q[..3] {
            *x *= 1_000_000;
        }
    }
    b.parents[0].controls[0][0] += 1;
    assert!(b.planar_boundary_links().unwrap().is_empty());
}
