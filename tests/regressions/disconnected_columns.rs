//! A transverse cut used to return two separate closed prisms as one body.
use super::data::{rect, sketch};
use super::layered_section;

#[test]
fn refuse_a_severed_plate() {
    let mut seed = 56871_u64;
    let mut draw = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % m
    };
    for k in 0..50 {
        let (x, y, s) = (draw(71) - 35, draw(47) - 23, 1 + draw(4));
        let height = s * (6 + draw(8));
        let (a, b) = (s * (2 + draw(6)), s * (21 + draw(7)));
        let (w, h) = if k % 2 == 0 { (a, b) } else { (b, a) };
        let stock = rect("plate", x, y, 20 * s, 20 * s, None);
        let slot = rect("slot", x, y, w, h, Some(height));
        let j = sketch(&stock, &[slot], height);
        let bytes = j.to_string();
        assert_eq!(
            layered_section(&j).unwrap_err(),
            "disconnected column material"
        );
        assert_eq!(j.to_string(), bytes);
    }
}
