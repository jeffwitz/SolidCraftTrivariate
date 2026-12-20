//! Offline sketch-derived boundary cycles, before any volumetric partition.
//! Exact on clamped quantized NURBS. Regularity of a parameterized curve is
//! not simplicity, coverage, or validity of a future incident volume.
use crate::exact::{
    bezier::{self, Q},
    nurbs, planar, speed, spline,
};
use crate::nurbs_cross::NurbsCurve2;
use num_traits::{One, Zero};
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, &'static str>;

/// One oriented sketch entity. Operation events use original knot coordinates,
/// not indices into an extracted or subsequently re-clocked control net.
pub struct Entity<'a> {
    pub id: &'a str,
    pub curve: &'a NurbsCurve2,
    pub events: &'a [Q],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Start {
    Entity,
    Protected,
    RetainedKnot,
    ClockSplit,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chart {
    pub start: Start,
    pub corner: bool,
    pub source: [Q; 2],
    /// Original parameter = a + (b-a) lambda*s/(1-s+lambda*s).
    pub lambda: Q,
    pub controls: Vec<[Q; 3]>,
    pub local_speed2: [Q; 2],
    /// Interval in the new unit clock of the entire entity.
    pub time: [Q; 2],
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rail {
    pub entity: String,
    pub charts: Vec<Chart>,
    pub removed_knots: Vec<Q>,
    /// Closed chart bounds including both one-sided speeds at each join.
    pub speed2: [Q; 2],
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cycle {
    pub operation: String,
    pub rails: Vec<Rail>,
}

fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}

struct Run {
    source: [Q; 2],
    net: speed::Net,
}

/// Invert *all* copies of an internal knot or keep the original two spans.
/// The test acts on a single homogeneous gauge, never just on tangency.
fn combine(a: &Run, b: &Run) -> Option<Run> {
    let degree = a.net.len() - 1;
    let at = &a.source[1];
    let mut knots = vec![a.source[0].clone(); degree + 1];
    knots.extend(vec![at.clone(); degree]);
    knots.extend(vec![b.source[1].clone(); degree + 1]);
    let mut net = a.net.clone();
    net.extend_from_slice(&b.net[1..]);
    for _ in 0..degree {
        (knots, net) = spline::remove_once(degree, &knots, &net, at).ok()?;
    }
    net.iter().all(|h| h[2] > Q::zero()).then(|| Run {
        source: [a.source[0].clone(), b.source[1].clone()],
        net,
    })
}

fn source_runs(entity: &Entity<'_>) -> Result<(Vec<Run>, Vec<Q>)> {
    let c = entity.curve;
    let spans = nurbs::extract_clamped_bezier(c.degree, &c.knots, &c.controls)
        .map_err(|_| "invalid or out-of-budget sketch NURBS")?;
    if entity.events.windows(2).any(|s| s[0] >= s[1])
        || entity
            .events
            .iter()
            .any(|e| *e <= q(c.knots[0]) || *e >= q(c.knots[c.controls.len()]))
    {
        return Err("unordered, duplicate or non-interior event");
    }
    let mut runs: Vec<Run> = Vec::new();
    let mut removed = Vec::new();
    for span in spans {
        let run = Run {
            source: span.interval.map(q),
            net: span.controls.into_iter().map(|p| p.map(q)).collect(),
        };
        if let Some(last) = runs.last_mut() {
            if last.net.last() != run.net.first() {
                return Err("discontinuous source");
            }
            if entity.events.binary_search(&run.source[0]).is_err() {
                if let Some(joined) = combine(last, &run) {
                    removed.push(run.source[0].clone());
                    *last = joined;
                    continue;
                }
            }
        }
        runs.push(run);
    }
    Ok((runs, removed))
}

struct Builder<'a> {
    charts: Vec<Chart>,
    ratio2: &'a Q,
    budget: usize,
}
impl Builder<'_> {
    fn add(&mut self, run: Run, start: Start, depth: usize) -> Result<()> {
        if self.charts.len() >= self.budget {
            return Err("rail chart budget");
        }
        if let Some((lambda, local_speed2)) = speed::clock(&run.net, self.ratio2)? {
            self.charts.push(Chart {
                start,
                corner: false,
                source: run.source,
                controls: speed::change_clock(&run.net, &lambda),
                lambda,
                local_speed2,
                time: [Q::zero(), Q::one()],
            });
            return Ok(());
        }
        if depth == 0 {
            return Err("speed proof indeterminate");
        }
        let [a, b] = run.source;
        let mid = (&a + &b) / q(2);
        let (left, right) = bezier::split(&run.net, &Q::new(1.into(), 2.into()));
        self.add(
            Run {
                source: [a, mid.clone()],
                net: left,
            },
            start,
            depth - 1,
        )?;
        self.add(
            Run {
                source: [mid, b],
                net: right,
            },
            Start::ClockSplit,
            depth - 1,
        )
    }
}

fn build(entity: &Entity<'_>, ratio2: &Q, budget: usize) -> Result<Rail> {
    if entity.events.len() >= budget {
        return Err("rail event budget");
    }
    let (runs, removed_knots) = source_runs(entity)?;
    let mut builder = Builder {
        charts: Vec::new(),
        ratio2,
        budget,
    };
    for run in runs {
        let [a, b] = &run.source;
        let mut prev = a;
        for next in entity.events.iter().filter(|e| *e > a && *e < b).chain([b]) {
            let start = if builder.charts.is_empty() {
                Start::Entity
            } else if entity.events.binary_search(prev).is_ok() {
                Start::Protected
            } else {
                Start::RetainedKnot
            };
            let unit = |x: &Q| (x - a) / (b - a);
            let net = bezier::restrict(&run.net, &unit(prev), &unit(next))?;
            builder.add(
                Run {
                    source: [prev.clone(), next.clone()],
                    net,
                },
                start,
                16,
            )?;
            prev = next;
        }
    }
    let mut charts = builder.charts;
    let ranges: Vec<_> = charts.iter().map(|c| c.local_speed2.clone()).collect();
    let (durations, speed2) = speed::durations(&ranges, ratio2)?;
    let mut t = Q::zero();
    for (c, d) in charts.iter_mut().zip(durations) {
        c.time = [t.clone(), &t + d];
        t = c.time[1].clone();
    }
    Ok(Rail {
        entity: entity.id.to_owned(),
        charts,
        removed_knots,
        speed2,
    })
}

fn direction(a: &[Q; 3], b: &[Q; 3]) -> planar::Point {
    std::array::from_fn(|k| &b[k] * &a[2] - &a[k] * &b[2])
}

/// Rebuild one already ordered, closed sketch cycle. No auto-snap, projection
/// or geometric test to invent incidences. No partially published result.
pub fn plan(
    operation: &str,
    entities: &[Entity<'_>],
    max_ratio: &Q,
    charts_per_entity: usize,
) -> Result<Cycle> {
    if operation.trim().is_empty()
        || entities.is_empty()
        || max_ratio < &Q::one()
        || !(1..=spline::MAX_EXTRACTED_CELLS).contains(&charts_per_entity)
    {
        return Err("invalid rail request");
    }
    let mut ids = BTreeSet::new();
    let mut rails = Vec::new();
    for e in entities {
        if e.id.trim().is_empty() || !ids.insert(e.id) {
            return Err("invalid or duplicate sketch entity");
        }
        rails.push(build(e, &(max_ratio * max_ratio), charts_per_entity)?);
    }
    let last = &rails.last().unwrap().charts.last().unwrap().controls;
    let mut prev = last[last.len() - 2..].to_vec();
    for chart in rails.iter_mut().flat_map(|r| &mut r.charts) {
        let net = &chart.controls;
        if !bezier::projectively_equal(&prev[1], &net[0]) {
            return Err("open sketch cycle");
        }
        let u = direction(&prev[0], &prev[1]);
        let v = direction(&net[0], &net[1]);
        chart.corner =
            !planar::cross2(&u, &v).is_zero() || &u[0] * &v[0] + &u[1] * &v[1] <= Q::zero();
        prev = net[net.len() - 2..].to_vec();
    }
    Ok(Cycle {
        operation: operation.to_owned(),
        rails,
    })
}
