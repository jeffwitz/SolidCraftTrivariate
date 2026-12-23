//! Guard the actual ordinary-test process, not just Cargo.toml defaults.
#[test]
fn qualification_keeps_debug_assertions_and_overflow_panics() {
    if std::env::var_os("T3_CHECKED_PROFILE").is_none() {
        return;
    }
    assert!(cfg!(debug_assertions), "T3 must keep debug assertions");
    let n = std::hint::black_box(u64::MAX);
    assert!(std::panic::catch_unwind(|| n + 1).is_err());
}
