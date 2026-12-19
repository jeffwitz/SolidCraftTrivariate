//! Draw both cuts through the standalone rational prism nets, at mid-depth.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    exact::bezier::{evaluate, Q},
    section_patches::{
        mixed_sweep::{
            direct::{extrude_corner, extrude_corners, RimSource},
            post::H,
        },
        PocketFrame,
    },
};
use std::fmt::Write;

fn q(i: i64) -> Q {
    Q::from_integer(i.into())
}
fn mm(n: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: 1,
    }
}

// B_i³(s) B_j^i(v/s) is the triangular Bernstein term at u=s-v.
fn curve(net: &[H], a: [i64; 2], b: [i64; 2]) -> String {
    let mut path = String::new();
    for i in 0..=24 {
        let [u, v] = std::array::from_fn(|k| q(a[k] * (24 - i) + b[k] * i) / q(96));
        let s = &u + &v;
        let t = if s == q(0) { q(0) } else { v / &s };
        let rows: Vec<_> = (0..4)
            .map(|k| {
                let first = k * (k + 1) / 2;
                evaluate(&net[first..=first + k], &t)
            })
            .collect();
        let [x, y, _, w] = evaluate(&rows, &s);
        let x = (&x / &w).to_f64().unwrap() * 30.;
        let y = (&y / &w).to_f64().unwrap() * 30.;
        write!(path, "{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" }).unwrap();
    }
    path
}

fn panel(x: i32, op: EdgeOperation, title: &str) -> Result<(), &'static str> {
    let p = [[14, 9], [0, 9], [0, 3], [3, 0], [14, 0]].map(|r| r.map(q));
    let frame = PocketFrame {
        origin: [0; 3].map(q),
        x_axis: [1, 0, 0].map(q),
        y_axis: [0, 1, 0].map(q),
        normal: [0, 0, 1].map(q),
    };
    let s = extrude_corner(&p, 0, &frame, &q(8), op, 12)?;
    println!(
        r##"<g transform="translate({x},0)"><text y="107" class="label">{title}</text><g transform="translate(0,414) scale(1,-1)" stroke-linejoin="round" fill="none">"##
    );
    let mut outlines = String::new();
    let mut treatment = String::new();
    for (i, e) in s.elements.iter().enumerate() {
        let net = s
            .bernstein(e)
            .chunks(4)
            .map(|p| evaluate(p, &(q(1) / q(2))))
            .collect::<Vec<_>>();
        let side = curve(&net, [4, 0], [0, 4]);
        let fill = match i {
            0 => "#fce5cc",
            _ if i % 2 == 1 => "#d5eee4",
            _ => "#ebf6f1",
        };
        let radial = curve(&net, [0, 0], [4, 0]);
        println!(
            r#"<path fill="{fill}" d="{radial}{}Z"/>"#,
            &side.replacen('M', "L", 1)
        );
        for k in 1..4 {
            for (p, r) in [([k, 0], [k, 4 - k]), ([0, k], [4 - k, k]), ([0, k], [k, 0])] {
                println!(
                    r##"<path stroke="#78b5a2" stroke-width=".8" d="{}"/>"##,
                    curve(&net, p, r)
                );
            }
        }
        outlines.push_str(&radial);
        if i == 0 {
            treatment = side;
        } else {
            outlines.push_str(&side);
        }
    }
    println!(
        r##"<path stroke="#16473e" stroke-width="2.3" d="{outlines}"/><path stroke="#cf6023" stroke-width="4" d="{treatment}"/></g></g>"##
    );
    Ok(())
}

fn main() -> Result<(), &'static str> {
    if std::env::args().nth(1).as_deref() == Some("--mixed") {
        return mixed();
    }
    println!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="507" viewBox="0 0 1000 507"><title>One extruded sketch, two triangular corner treatments</title>
<style>text{{font-family:sans-serif;font-size:16px;fill:#173c36}}.label{{font-weight:bold;font-size:19px;fill:#07775e}}</style>
<rect width="1000" height="507" fill="#fffdf9"/>
<text x="40" y="46" style="font-size:25px;font-weight:bold">One extruded sketch · Mid-depth sections</text>
<path d="M40,66H960 M500,88V419" stroke="#bfd8cd"/>"##
    );
    panel(
        40,
        EdgeOperation::Fillet { radius_mm: mm(3) },
        "Fillet · radius 3 mm",
    )?;
    panel(
        540,
        EdgeOperation::Chamfer {
            setback_first_mm: mm(2),
            setback_second_mm: mm(4),
        },
        "Chamfer · setbacks 2 and 4 mm",
    )?;
    println!(
        r##"<path d="M40,463h34" stroke="#cf6023" stroke-width="4"/><text x="85" y="469">Treated edge in section</text>
<path d="M341,463h34" stroke="#16473e" stroke-width="2.3"/><text x="386" y="469">Prism boundaries (C⁰ joins)</text>
<path d="M683,463h34" stroke="#78b5a2"/><text x="728" y="469">Barycentric coordinate lines</text></svg>"##
    );
    Ok(())
}

fn mixed() -> Result<(), &'static str> {
    let p = [[0, 0], [16, 0], [16, 10], [0, 10]].map(|r| r.map(q));
    let f = PocketFrame {
        origin: [0; 3].map(q),
        x_axis: [1, 0, 0].map(q),
        y_axis: [0, 1, 0].map(q),
        normal: [0, 0, 1].map(q),
    };
    let round = |r| EdgeOperation::Fillet { radius_mm: mm(r) };
    let bevel = |a, b| EdgeOperation::Chamfer {
        setback_first_mm: mm(a),
        setback_second_mm: mm(b),
    };
    let ops = [
        (0, round(2)),
        (1, bevel(4, 2)),
        (2, round(3)),
        (3, bevel(2, 3)),
    ];
    let fan = extrude_corners(&p, &ops, &f, &q(8), 8)?;
    println!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="674" viewBox="0 0 1240 674"><title>Mixed prism fan</title>
    <style>text{{font-family:DejaVu Sans,sans-serif;font-size:17px;fill:#173c36}}.hdr{{font-weight:bold;font-size:19px;fill:#355c62}}</style>
    <rect width="1240" height="674" fill="#f9fcfb"/><text x="38" y="51" style="font-size:29px;font-weight:bold">One sketch · Two fillets and two chamfers</text>
    <text x="38" y="86">16 × 10 mm rectangle   /   8 mm extrusion   /   8 rational Bézier prisms</text>
    <path d="M38,111H1200 M588,140V578 M38,602H1200" stroke="#b6c8c8"/>
    <text x="42" y="155" class="hdr">Section and coordinate lines</text><text x="625" y="155" class="hdr">Prismatic extrusion</text>"##
    );
    let mut front = String::new();
    let mut grid = String::new();
    let mut rim = String::new();
    let mut sides = String::new();
    for (e, source) in fan.spline.elements.iter().zip(&fan.rim) {
        let net = fan
            .spline
            .bernstein(e)
            .chunks(4)
            .map(|p| p[0].clone())
            .collect::<Vec<_>>();
        let a = curve(&net, [0, 0], [4, 0]);
        let b = curve(&net, [4, 0], [0, 4]);
        let (fill, stroke, side) = match source {
            RimSource::Side(_) => ("#e6f3f0", "#205c56", "#77b6ae"),
            RimSource::Treatment {
                operation: EdgeOperation::Fillet { .. },
                ..
            } => ("#ffdfb8", "#ca5914", "#ec984f"),
            _ => ("#d6e5ff", "#245abe", "#799ed8"),
        };
        writeln!(
            front,
            r##"<path fill="{fill}" stroke="#205c56" stroke-width="2" d="{a}{}Z"/>"##,
            b.replacen('M', "L", 1)
        )
        .unwrap();
        writeln!(rim, r#"<path stroke="{stroke}" stroke-width="4" d="{b}"/>"#).unwrap();
        for k in 1..4 {
            for (p, r) in [([k, 0], [k, 4 - k]), ([0, k], [4 - k, k]), ([0, k], [k, 0])] {
                writeln!(
                    grid,
                    r##"<path stroke="#68908c" stroke-width="0.8" d="{}"/>"##,
                    curve(&net, p, r)
                )
                .unwrap();
            }
        }
        extruded_side(&mut sides, &net, b, side);
    }
    println!(
        r##"<g fill="none" stroke-linejoin="round"><g transform="translate(53,514) scale(1,-1)">{front}{grid}{rim}</g>
    <g transform="translate(621,577) scale(1,-1)">{sides}{front}{rim}</g></g>
    <text x="51" y="196" style="fill:#245abe">2 / 3 mm</text><text x="462" y="196" style="fill:#ca5914">R 3 mm</text>
    <text x="51" y="548" style="fill:#ca5914">R 2 mm</text><text x="450" y="548" style="fill:#245abe">4 / 2 mm</text>
    <path d="M40,636h38" stroke="#ca5914" stroke-width="5"/><text x="94" y="642">Exact circular fillet</text>
    <path d="M355,636h38" stroke="#245abe" stroke-width="5"/><text x="409" y="642">Two-setback chamfer</text>
    <path d="M730,636h38" stroke="#205c56" stroke-width="3"/><text x="784" y="642">Radial prism interfaces: C⁰</text></svg>"##
    );
    Ok(())
}

fn extruded_side(sides: &mut String, net: &[H], mut path: String, side: &str) {
    for j in (0..=24).rev() {
        let [x, y, _, w] = evaluate(&net[6..10], &(q(j) / q(24)));
        let (x, y) = (
            (&x / &w).to_f64().unwrap() * 30.,
            (&y / &w).to_f64().unwrap() * 30.,
        );
        write!(path, "L{:.2},{:.2}", x + 88., y + 92.).unwrap();
    }
    // Paint walls facing the projection offset last.
    let vertex = |i: usize, k: usize| (&net[i][k] / &net[i][3]).to_f64().unwrap();
    let dx = vertex(9, 0) - vertex(6, 0);
    let dy = vertex(9, 1) - vertex(6, 1);
    let target = if dy * 88. - dx * 92. >= 0. {
        sides.len()
    } else {
        0
    };
    sides.insert_str(
        target,
        &format!(r##"<path stroke="#205c56" stroke-width="1.5" fill="{side}" d="{path}Z"/>"##),
    );
}
