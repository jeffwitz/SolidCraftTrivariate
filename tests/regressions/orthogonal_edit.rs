use super::*;

// A fresh integer height and the tick-form token after its reversal used
// to produce different bytes even when every homogeneous control agreed.
#[test]
fn restoring_height_restores_revision_bytes() {
    let f = twin().compile(BASE).unwrap();
    let h = f.design_rows().unwrap()[0].ticks[0];
    let edited = f.with_design_lengths(0, &[2 * h]).unwrap();
    let reverted = edited.with_design_lengths(0, &[h]).unwrap();
    assert_eq!(f.revision().1, reverted.revision().1);
    assert_eq!(f.revision().0, reverted.revision().0);
}
