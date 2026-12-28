//! Standalone experiment. No production dispatch, planner or model change.
mod contacts;
mod geometry;
mod layout;
mod native;
use contacts::Key;
use geometry::*;
use solidcraft_trivariate::json::{object, parse, Json};
use std::io::Read;

type Result<T> = std::result::Result<T, &'static str>;
fn num(n: impl ToString) -> Json {
    Json::Number(n.to_string())
}
fn text(s: impl Into<String>) -> Json {
    Json::String(s.into())
}
fn array<T>(v: impl IntoIterator<Item = T>, f: impl FnMut(T) -> Json) -> Json {
    Json::Array(v.into_iter().map(f).collect())
}
fn quad_json(q: &Quad) -> Json {
    array(q, |p| array(*p, num))
}

#[derive(Clone, Copy, PartialEq)]
enum Search {
    All,
    Contacts,
    Nearest,
}
fn candidates(s: &Scene, search: Search) -> (Vec<layout::Bridge>, Vec<Json>) {
    let cues = contacts::detect(s);
    let nearest = contacts::nearest(s);
    let mut rows = Vec::new();
    let mut bridges = Vec::new();
    for (i, a) in s.cuts.iter().enumerate() {
        for (j, b) in s.cuts.iter().enumerate().skip(i + 1) {
            for u in 0..a.len() {
                for v in 0..b.len() {
                    let key = [i, u, j, v];
                    let cue = cues.get(&key);
                    let suggested = cue.is_some_and(|c| c.clear);
                    let closest = nearest.contains(&key);
                    if search == Search::Contacts && !suggested
                        || search == Search::Nearest && !closest
                    {
                        continue;
                    }
                    let (q, status, k) = layout::evaluate(s, key);
                    if let Some(k) = k {
                        bridges.push(layout::Bridge {
                            key,
                            quad: q,
                            k,
                            suggested,
                        });
                    }
                    rows.push(object([
                        ("key", array(key, num)),
                        ("cue", text(cue.map_or("none", |c| c.kind))),
                        ("proposed", Json::Bool(suggested)),
                        ("nearest", Json::Bool(closest)),
                        ("disks", cue.map_or(Json::Null, |c| c.witnesses())),
                        ("status", text(status)),
                        ("ceiling", k.map_or(Json::Null, num)),
                    ]));
                }
            }
        }
    }
    (bridges, rows)
}

fn run() -> std::result::Result<String, Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args.next().ok_or("expected recipe path or -")?;
    let mut mode = "report";
    let mut search = Search::All;
    let mut rail = layout::Rail::Uniform;
    for arg in args {
        match arg.as_str() {
            "--contacts-only" if search == Search::All => search = Search::Contacts,
            "--nearest-only" if search == Search::All => search = Search::Nearest,
            "--slide" if rail == layout::Rail::Uniform => rail = layout::Rail::Slide,
            "--redistribute" if rail == layout::Rail::Uniform => rail = layout::Rail::Redistribute,
            "--native" if mode == "report" => mode = "native",
            "--step" if mode == "report" => mode = "step",
            _ => return Err("unexpected option".into()),
        }
    }
    let mut input = String::new();
    if path == "-" {
        std::io::stdin().read_to_string(&mut input)?;
    } else {
        input = std::fs::read_to_string(path)?;
    }
    let s = Scene::parse(&parse(&input)?)?;
    let (bridges, rows) = candidates(&s, search);
    let plans = layout::solve(&s, &bridges, rail);
    if mode != "report" {
        let p = plans.first().ok_or("no complete layout in this search")?;
        let body = native::reopen(&s, &p.cells)?;
        return Ok(if mode == "step" {
            body.export_step()?
        } else {
            body.to_json().to_string()
        });
    }
    Ok(object([
        ("grid", num(GRID)),
        (
            "search",
            text(match search {
                Search::All => "all",
                Search::Contacts => "contacts",
                Search::Nearest => "nearest",
            }),
        ),
        ("pairs", Json::Array(rows)),
        ("plans", array(&plans, layout::Plan::json)),
    ])
    .to_string())
}

fn main() {
    match run() {
        Ok(data) => println!("{data}"),
        Err(e) => {
            eprintln!("{e}");
            std::process::exit(1)
        }
    }
}
