//! Coverage of a rectangular prism by an ordered chain of ruled restrictions.
//! Input axes are world coordinate indices in the order (normal, across,
//! height); parameter axes are in the order (chain, radial, height).
use super::{bezier::Q, ruled_plane::RuledPlaneSplit, spline_tensor as tensor};
use num_traits::Zero;

/// Certify containment (not equality) of the physical box. The slices must
/// follow the same radial and vertical orientations across every seam. An
/// admitted chart's projection on the first two world axes is independent
/// of its height parameter. For each fixed normal coordinate the ruled
/// segment then has a unique, continuous radial parameter along the chain.
/// The intermediate value theorem covers the across interval. The same
/// argument along the height coordinate covers the requested vertical range.
pub fn covers_box(
    patches: &[RuledPlaneSplit],
    parameters: [usize; 3],
    world: [usize; 3],
    bounds: &[[Q; 2]; 3],
) -> Result<(), &'static str> {
    let permutation = |mut p: [usize; 3]| {
        p.sort_unstable();
        p == [0, 1, 2]
    };
    if patches.is_empty()
        || !permutation(parameters)
        || !permutation(world)
        || bounds.iter().any(|b| b[0] >= b[1])
    {
        return Err("invalid ruled strip box");
    }
    let [chain, radial, height] = parameters;
    let [normal, across, up] = world;
    let mut previous: Option<([usize; 2], Vec<&[Q; 4]>)> = None;
    for (p, patch) in patches.iter().enumerate() {
        let shape = patch.degrees.map(|x| x + 1);
        if shape[radial] != 2 || tensor::control_count(shape).ok() != Some(patch.lower.len()) {
            return Err("invalid ruled strip shape");
        }
        let point = |i: usize, j: usize, k: usize| {
            let mut at = [0; 3];
            at[chain] = i;
            at[radial] = j;
            at[height] = k;
            &patch.lower[tensor::index(shape, at)]
        };
        let face = |i: usize| {
            (0..2)
                .flat_map(|j| (0..shape[height]).map(move |k| point(i, j, k)))
                .collect::<Vec<_>>()
        };
        let current = face(0);
        if let Some((dims, prev)) = &previous {
            if *dims != [2, shape[height]]
                || !prev
                    .iter()
                    .zip(&current)
                    .all(|(a, b)| (0..4).all(|c| &a[c] * &current[0][3] == &b[c] * &prev[0][3]))
            {
                return Err("ruled strip seams do not have a common map");
            }
        }
        for i in 0..shape[chain] {
            for j in 0..2 {
                let base = point(i, j, 0);
                if base[3] <= Q::zero() || base[normal] != &bounds[0][1 - j] * &base[3] {
                    return Err("ruled strip does not span the two normal planes");
                }
                if base[up] > &bounds[2][0] * &base[3]
                    || point(i, j, shape[height] - 1)[up] < &bounds[2][1] * &base[3]
                {
                    return Err("ruled strip has insufficient height");
                }
                if (p == 0 && i == 0 && base[across] > &bounds[1][0] * &base[3])
                    || (p + 1 == patches.len()
                        && i + 1 == shape[chain]
                        && base[across] < &bounds[1][1] * &base[3])
                {
                    return Err("ruled strip does not cover the across interval");
                }
                for k in 1..shape[height] {
                    let h = point(i, j, k);
                    if [normal, across, 3]
                        .iter()
                        .any(|&axis| h[axis] != base[axis])
                    {
                        return Err("ruled strip projection depends on height");
                    }
                }
            }
        }
        previous = Some(([2, shape[height]], face(shape[chain] - 1)));
    }
    Ok(())
}

/// Return degree-one temporary charts for the physical box, split along its
/// source seams. Each chart has (normal, across, height) parameters. Its eight
/// homogeneous controls are encoded in the project's integer format. The
/// outer and inner rectangular faces are *reparameterized*; coupling the
/// complementary material requires transferring these face maps as well.
pub fn rectify_box(
    patches: &[RuledPlaneSplit],
    parameters: [usize; 3],
    world: [usize; 3],
    bounds: &[[Q; 2]; 3],
) -> Result<Vec<[[i64; 4]; 8]>, &'static str> {
    use num_integer::Integer;
    use num_traits::{One, ToPrimitive};
    covers_box(patches, parameters, world, bounds)?;
    let [chain, radial, height] = parameters;
    let [normal, across, up] = world;
    // Keep an identical homogeneous control pair on either side of a seam.
    // The common weight along height preserves affine physical height.
    let make_rail = |ys: &[Q; 2]| -> Result<[[[i64; 4]; 2]; 2], &'static str> {
        let mut rail = [[[0; 4]; 2]; 2];
        for j in 0..2 {
            let x = &bounds[0][j];
            let y = &ys[j];
            let w = [x, y, &bounds[2][0], &bounds[2][1]]
                .iter()
                .fold(num_bigint::BigInt::one(), |s, q| s.lcm(q.denom()));
            for k in 0..2 {
                let h = &mut rail[j][k];
                for (i, q) in [(normal, x), (across, y), (up, &bounds[2][k])] {
                    h[i] = (q.numer() * (&w / q.denom()))
                        .to_i64()
                        .ok_or("rectified ruled strip exceeds i64")?;
                }
                h[3] = w.to_i64().ok_or("rectified ruled strip exceeds i64")?;
            }
        }
        Ok(rail)
    };
    let mut left_y = [bounds[1][0].clone(), bounds[1][0].clone()];
    let mut left = make_rail(&left_y)?;
    let mut out = Vec::new();
    for (i, patch) in patches.iter().enumerate() {
        let shape = patch.degrees.map(|d| d + 1);
        let right_y = if i + 1 == patches.len() {
            [bounds[1][1].clone(), bounds[1][1].clone()]
        } else {
            std::array::from_fn(|j| {
                let mut at = [0; 3];
                at[chain] = shape[chain] - 1;
                at[radial] = 1 - j;
                at[height] = 0;
                let h = &patch.lower[tensor::index(shape, at)];
                &h[across] / &h[3]
            })
        };
        if (0..2).any(|j| right_y[j] <= left_y[j] || right_y[j] > bounds[1][1]) {
            return Err("interior ruled strip seam leaves the rectangular box");
        }
        let right = make_rail(&right_y)?;
        // At both normal planes the across interval is strictly positive.
        // Its two boundaries are segments, so their order persists throughout.
        // At any fixed normal coordinate the across coordinate is a convex
        // combination, at fixed physical fraction, of two strictly increasing
        // rational linear functions. Hence it increases across the entire quad.
        let odd = (world[0] > world[1]) ^ (world[0] > world[2]) ^ (world[1] > world[2]);
        out.push(std::array::from_fn(|n| {
            let j = n / 4;
            let k = n % 2;
            let side = n / 2 % 2;
            if (side == 0) ^ odd {
                left[j][k]
            } else {
                right[j][k]
            }
        }));
        left = right;
        left_y = right_y;
    }
    Ok(out)
}
