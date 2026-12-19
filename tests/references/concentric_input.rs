use solidcraft_trivariate::edge_ops::curves::RationalBezierSpan as Span;
pub fn section() -> Vec<Span> {
    include_str!("concentric_section.txt")
        .lines()
        .map(|line| {
            let v: Vec<i128> = line
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            Span {
                degree: 3,
                controls: v.chunks_exact(3).map(|p| [p[0], p[1], 0, p[2]]).collect(),
            }
        })
        .collect()
}
