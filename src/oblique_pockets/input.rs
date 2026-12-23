//! Admission of the ordered, equal-width graph arrangement. All predicates
//! use the authored coefficients and parameter intervals, not a sampled mesh.
use super::*;
use crate::{
    curved_skeleton::decimal,
    exact::spline::MAX_EXTRACTED_CELLS,
    nurbs_body::codec::{exact_scalar as scalar, tuple},
    stations::recipe,
};

fn interval(j: &Json) -> Result<[Q; 2]> {
    let pair = tuple(j, scalar)?;
    if pair[0] >= pair[1] {
        return Err("unordered oblique interval");
    }
    Ok(pair)
}
fn profile(j: &Json, degree: usize) -> Result<String> {
    let name = j.field("id")?.text()?;
    if name.trim().is_empty()
        || j.field("degree")?.number::<usize>()? != degree
        || j.field("whole_loop_corner_order")?.text()? != "G0"
    {
        return Err("invalid oblique profile identity, degree or corner order");
    }
    Ok(name.into())
}
fn graph(j: &Json) -> Result<Span> {
    let h: [[Q; 3]; 3] = tuple(j, |p| tuple(p, scalar))?;
    let w = &h[0][2];
    if !w.is_positive() || h.iter().any(|p| p[2] != *w) {
        return Err("oblique span needs a positive constant weight");
    }
    let x = h.each_ref().map(|p| &p[0] / w);
    if x[0] >= x[2] || &x[1] - &x[0] != &x[2] - &x[1] {
        return Err("oblique span needs increasing affine abscissa");
    }
    Ok(Span {
        x,
        y: h.each_ref().map(|p| &p[1] / w),
    })
}
fn joins(spans: &[Span], domains: &[[Q; 2]]) -> Result<()> {
    // Compare one-sided first and second derivatives in the authored
    // parameter. Common factors of two cancel; x is affine on each span.
    let second = |s: &Span| &s.y[2] - &s.y[1] - (&s.y[1] - &s.y[0]);
    for (p, d) in spans.windows(2).zip(domains.windows(2)) {
        let u = &d[0][1] - &d[0][0];
        let v = &d[1][1] - &d[1][0];
        if d[0][1] != d[1][0]
            || [&p[0].x, &p[0].y]
                .into_iter()
                .zip([&p[1].x, &p[1].y])
                .any(|(l, r)| l[2] != r[0] || (&l[2] - &l[1]) * &v != (&r[1] - &r[0]) * &u)
            || second(&p[0]) * v.pow(2) == second(&p[1]) * u.pow(2)
        {
            return Err("oblique graph join must be C1 and not C2");
        }
    }
    Ok(())
}
fn spline(a: &Json, footprint: &[Q; 2]) -> Result<Vec<Span>> {
    a.keys(&[
        "id",
        "degree",
        "knots",
        "parameter_spans",
        "lower_wall_homogeneous_controls",
        "upper_wall_offset_mm",
        "internal_join",
        "whole_loop_corner_order",
    ])?;
    let raw = a.field("lower_wall_homogeneous_controls")?.items()?;
    let intervals = a.field("parameter_spans")?.items()?;
    let knots = a.field("knots")?.items()?;
    if raw.len() < 2
        || raw.len() > MAX_EXTRACTED_CELLS
        || raw.len() != intervals.len()
        || knots.len() != raw.len() + 5
        || a.field("internal_join")?.text()? != "C1_not_C2"
    {
        return Err("oblique graph needs clamped quadratic C1 spans");
    }
    let spans = raw.iter().map(graph).collect::<Result<Vec<_>>>()?;
    let domains = intervals.iter().map(interval).collect::<Result<Vec<_>>>()?;
    joins(&spans, &domains)?;
    let end = raw.len() - 1;
    let expected = std::iter::repeat_n(&domains[0][0], 2)
        .chain(domains.iter().map(|d| &d[0]))
        .chain(std::iter::repeat_n(&domains[end][1], 3));
    for (k, v) in knots.iter().zip(expected) {
        if scalar(k)? != *v {
            return Err("oblique profile knots disagree with spans");
        }
    }
    if spans[0].x[0] != footprint[0] || spans[end].x[2] != footprint[1] {
        return Err("oblique graph footprint mismatch");
    }
    Ok(spans)
}
fn tool(j: &Json, owner: &str) -> Result<Tool> {
    j.keys(&["profile", "direction_per_depth", "depth_mm"])?;
    let [x, slope, z] = tuple(j.field("direction_per_depth")?, scalar)?;
    let depth = scalar(j.field("depth_mm")?)?;
    if j.field("profile")?.text()? != owner
        || !x.is_zero()
        || z != -Q::one()
        || !depth.is_positive()
    {
        return Err("wrong oblique profile order, travel or depth");
    }
    Ok(Tool {
        owner: owner.into(),
        slope,
        depth,
    })
}

fn placement(j: &Json) -> Result<Frame> {
    let mut keys = vec![
        "family",
        "stock_bounds_xyz_mm",
        "sketch_plane",
        "footprint_x_mm",
        "profile_a",
        "profile_b",
        "tools",
    ];
    if let Ok(note) = j.field("scope") {
        keys.push("scope");
        let fields = ["method", "partition", "unsupported_smooth_oval_profile"];
        note.keys(&fields)?;
        for k in fields {
            note.field(k)?.text()?;
        }
    }
    let frame = if let Ok(j) = j.field("frame") {
        keys.push("frame");
        let f = recipe::frame(j).map_err(|_| "invalid oblique frame")?;
        f.validate().map_err(|_| "invalid oblique rotation")?;
        f
    } else {
        Frame::default()
    };
    j.keys(&keys)?;
    if j.field("family")?.text()? != crate::oblique_pockets_json::FAMILY {
        return Err("unknown oblique family");
    }
    Ok(frame)
}
pub(super) fn read(j: &Json) -> Result<Design> {
    let frame = placement(j)?;
    let [x, y, z] = tuple(j.field("stock_bounds_xyz_mm")?, interval)?;
    let plane = j
        .field("sketch_plane")?
        .text()?
        .strip_prefix("z=")
        .ok_or("oblique top plane expected")?;
    if decimal(&crate::json::parse(plane).map_err(|_| "invalid oblique plane")?)? != z[1] {
        return Err("oblique sketch not on top");
    }
    let footprint = interval(j.field("footprint_x_mm")?)?;
    let (a, b) = (j.field("profile_a")?, j.field("profile_b")?);
    b.keys(&[
        "id",
        "degree",
        "x_interval_mm",
        "y_interval_mm",
        "whole_loop_corner_order",
    ])?;
    let (first, second) = (profile(a, 2)?, profile(b, 1)?);
    let spans = spline(a, &footprint)?;
    let width = scalar(a.field("upper_wall_offset_mm")?)?;
    let [base, high] = interval(b.field("y_interval_mm")?)?;
    if first == second
        || footprint[0] <= x[0]
        || footprint[1] >= x[1]
        || interval(b.field("x_interval_mm")?)? != footprint
        || high - &base != width
    {
        return Err("oblique profiles require distinct ids, common internal ends and equal width");
    }
    let [one, two] = j.field("tools")?.items()? else {
        return Err("two ordered oblique tools required");
    };
    let (a, b) = (tool(one, &first)?, tool(two, &second)?);
    if b.depth >= a.depth || a.depth >= &z[1] - &z[0] || a.slope <= b.slope {
        return Err("oblique arrangement needs ordered blind depths and converging tools");
    }
    Ok(Design {
        x,
        y,
        z,
        spans,
        a,
        b,
        base,
        width,
        frame,
    })
}
