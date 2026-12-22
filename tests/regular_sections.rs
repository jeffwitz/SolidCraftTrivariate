#[path = "references/stations/mod.rs"]
mod data;
use data::{oracle::*, *};
use solidcraft_trivariate::{json::Json, section_patches::regular_section};
use std::time::Instant;
fn similarity(j: &Json, s: i64, [u, v]: [i64; 2], turn: bool) -> Json {
    let mut j = j.clone();
    let change = |p: &mut Json| {
        let points = if p.field("vertices").is_ok() {
            array(fields(p).get_mut("vertices").unwrap())
        } else {
            let e = &mut array(fields(p).get_mut("nurbs_entities").unwrap())[0];
            array(fields(e).get_mut("controls").unwrap())
        };
        for pt in points {
            let a = array(pt);
            let w = a.get(2).map_or(1, |x| x.number().unwrap());
            let [x, y] = [0, 1].map(|i| a[i].number::<i64>().unwrap());
            let [x, y] = if turn { [-y, x] } else { [x, y] };
            a[0] = Json::Number((s * x + u * w).to_string());
            a[1] = Json::Number((s * y + v * w).to_string());
        }
    };
    change(fields(&mut j).get_mut("outer").unwrap());
    for op in array(fields(&mut j).get_mut("operations").unwrap()) {
        change(op)
    }
    j
}
fn verify(j: &Json) -> Result<(usize, usize, usize), String> {
    let sec = regular_section(j)?;
    let b = sec.unit_prism();
    let info = b.validate_structure()?;
    b.validate_interface_orientation()?;
    let m = integrate(b, Some(j))?;
    if !close(m[0], area(j)) || !close(m[3], 0.5) {
        return Err(format!("oracle area {} instead of {}", m[0], area(j)));
    }
    if !sec.within_limit() {
        return Err("quality not certified".into());
    }
    Ok((info.parents, info.spans, info.controls))
}
#[test]
fn generated_profiles() {
    for p in profiles(11) {
        let j = p.recipe();
        let a = verify(&j).unwrap_or_else(|e| panic!("{p:?} {e}"));
        let sec = regular_section(&similarity(&j, 3, [-17, 41], true)).unwrap();
        assert!(sec.within_limit());
        assert_eq!(a.0, sec.unit_prism().parents.len());
    }
}
#[test]
fn true_corners_and_side_knots() {
    let tri = sketch(&poly("s", &[[0, 0], [11, 0], [3, 7]], None), &[], 8);
    let flat = sketch(
        &poly("s", &[[0, 0], [1, 0], [8, 0], [8, 8], [0, 8]], None),
        &[],
        8,
    );
    for (j, maps) in [(&tri, 3), (&flat, 1)] {
        for q in [
            j.clone(),
            similarity(j, 2, [7, -15], true),
            similarity(j, 1, [-3, 5], false),
        ] {
            assert_eq!(verify(&q).unwrap().0, maps);
        }
    }
}
#[test]
fn refuses_invalid_input_without_mutation() {
    let stock = rect("stock", 0, 0, 10, 10, None);
    for j in [
        sketch(
            &stock,
            &[
                rect("one", 0, 0, 2, 2, Some(8)),
                rect("two", 4, 0, 2, 2, Some(8)),
            ],
            8,
        ),
        sketch(&stock, &[rect("one", 8, 0, 2, 2, Some(8))], 8),
        sketch(
            &poly("s", &[[0, 0], [10, 10], [0, 10], [10, 0]], None),
            &[],
            8,
        ),
        sketch(&stock, &[rect("one", 0, 0, 2, 2, Some(4))], 8),
    ] {
        for q in [j.clone(), similarity(&j, 3, [4, 7], true)] {
            let before = q.to_string();
            assert!(regular_section(&q).is_err());
            assert_eq!(q.to_string(), before);
        }
    }
}
#[test]
fn positive_but_unqualified() {
    let j = sketch(&rect("stock", 0, 0, 100, 1, None), &[], 1);
    assert!(!regular_section(&j).unwrap().within_limit());
}

#[test]
#[ignore = "development probes or one explicitly seeded run per frozen revision"]
fn cohort() {
    let seed = std::env::var("STATION_RESERVED_SHA")
        .ok()
        .map(|sha| u64::from_str_radix(&sha[..16], 16).unwrap());
    let all = sections(seed);
    let run = |i: usize, (name, j): &(String, Json)| {
        let start = Instant::now();
        let result = verify(j);
        let us = start.elapsed().as_micros();
        eprintln!("ROW\t{i}\t{name}\t{us}\t{result:?}");
    };
    if seed.is_none() {
        if let Ok(list) = std::env::var("DEV_INDICES") {
            for i in list.split(',').map(|s| s.parse::<usize>().unwrap()) {
                run(i, &all[i]);
            }
            return;
        }
    }
    std::thread::scope(|s| {
        for k in 0..4 {
            let run = &run;
            let all = &all;
            s.spawn(move || {
                for i in (k..all.len()).step_by(4) {
                    run(i, &all[i]);
                }
            });
        }
    });
}
