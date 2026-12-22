/// Run exactly the supplied cases. A panic or missing observation is not a pass.
pub fn cases<T: Sync>(
    inputs: &[T],
    run: impl Fn(usize, &T) -> (String, u128, Result<(usize, usize, usize), String>) + Sync,
) {
    let one = |i: usize| {
        let (key, us, res) = run(i, &inputs[i]);
        eprintln!("ROW\t{i}\t{key}\t{us}\t{res:?}");
    };
    if std::env::var_os("STATION_RESERVED_SHA").is_none() {
        if let Ok(list) = std::env::var("DEV_INDICES") {
            for i in list.split(',') {
                one(i.parse().unwrap())
            }
            return;
        }
    }
    std::thread::scope(|s| {
        for k in 0..4 {
            let one = &one;
            s.spawn(move || {
                for i in (k..inputs.len()).step_by(4) {
                    one(i)
                }
            });
        }
    });
}
#[allow(dead_code)]
pub fn seed() -> Option<u64> {
    std::env::var("STATION_RESERVED_SHA")
        .ok()
        .map(|sha| u64::from_str_radix(&sha[..16], 16).unwrap())
}
