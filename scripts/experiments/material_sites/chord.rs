//! Independent trial. No physical-site functions, no modification of the CAD file.
use solidcraft_trivariate::{
    json::{object, parse},
    nurbs_body::{map_class::MapClass, NurbsBody},
    nurbs_volume::NurbsVolume,
};
type R<T> = Result<T, &'static str>;
fn regular(p: &NurbsVolume) -> bool {
    p.extract_bezier().is_ok_and(|spans| {
        spans
            .iter()
            .all(|v| matches!(v.map_class(), Ok(MapClass::Regular)))
    })
}
fn rows(p: &NurbsVolume, a: usize, inside: bool) -> Vec<[usize; 4]> {
    let mut rows = Vec::new();
    let b = (a + 1) % 3;
    let c = (a + 2) % 3;
    let n = p.shape;
    let s = [n[1] * n[2], n[2], 1];
    let l = inside as usize;
    for j in l..n[b] - l {
        for k in l..n[c] - l {
            rows.push(std::array::from_fn(|i| i * s[a] + j * s[b] + k * s[c]));
        }
    }
    rows
}
fn marked(p: &NurbsVolume, a: usize) -> bool {
    if p.degrees[a] != 3 || p.shape[a] != 4 || p.controls.iter().any(|v| v[3] != p.controls[0][3]) {
        return false;
    }
    let dist = |i: usize, j: usize| {
        (0..3)
            .map(|k| ((p.controls[i][k] as i128 - p.controls[j][k] as i128) as f64).powi(2))
            .sum::<f64>()
    };
    rows(p, a, false)
        .iter()
        .any(|&[i, j, k, l]| dist(i, j).min(dist(k, l)) * 10000. < dist(i, l))
}
fn relax(p: &NurbsVolume, a: usize) -> R<NurbsVolume> {
    let mut src = p.clone();
    for b in 0..3 {
        if src.degrees[b] < 2 {
            src = src.elevate_degree(b, 2).map_err(|_| "degree elevation")?;
        }
    }
    let mut out = src.clone();
    let num = |x: i128| i64::try_from(x).map_err(|_| "encoding overflow");
    for v in &mut out.controls {
        for x in v {
            *x = num(3 * i128::from(*x))?;
        }
    }
    for [i, j, k, l] in rows(&src, a, true) {
        for d in 0..4 {
            let x = i128::from(src.controls[i][d]);
            let y = i128::from(src.controls[l][d]);
            out.controls[j][d] = num(2 * x + y)?;
            out.controls[k][d] = num(x + 2 * y)?;
        }
    }
    for b in 0..3 {
        let stride = src.shape[b + 1..].iter().product::<usize>();
        for (i, (v, w)) in src.controls.iter().zip(&out.controls).enumerate() {
            let u = i / stride % src.shape[b];
            if (u == 0 || u + 1 == src.shape[b])
                && v.map(|x| i128::from(x) * 3) != w.map(i128::from)
            {
                return Err("face changed");
            }
        }
    }
    if !regular(&out) {
        return Err("orientation indeterminate");
    }
    Ok(out)
}
fn main() -> R<()> {
    let text = std::fs::read_to_string("../feature.json").map_err(|_| "input")?;
    let job = std::fs::read_to_string("job.json").map_err(|_| "job")?;
    let n = parse(&job)?
        .field("plan")?
        .field("max_cells")?
        .number::<usize>()?;
    let mut b = NurbsBody::from_json(parse(&text)?.field("body")?)?;
    b.validate_structure()?;
    let old = b.certified_spans(n)?;
    for p in &mut b.parents {
        for a in 0..3 {
            if !marked(p, a) || !regular(p) {
                continue;
            }
            match relax(p, a) {
                Ok(new) => {
                    eprintln!("accepted {} {a}", p.id);
                    *p = new;
                    break;
                }
                Err(msg) => eprintln!("refused {} {a}: {msg}", p.id),
            }
        }
    }
    b.validate_structure()?;
    let new = b.certified_spans(n)?;
    if old.len() != new.len()
        || !old.iter().zip(&new).all(|(x, y)| {
            x.source.parent_id == y.source.parent_id && x.bounds == y.bounds && x.class == y.class
        })
    {
        return Err("cover changed");
    }
    println!("{}", object([("body", b.to_json())]));
    Ok(())
}
