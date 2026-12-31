//! Resolve constraint indices in the original SolidCraft sketch. Removing
//! construction curves or filtering selected profiles first changes indices.
//! A guide carries a geometric support only. It never names a design face.
use super::{literal, xy, BTreeMap, BTreeSet, Json, Point, Result, Q};
use crate::{
    exact::planar::{cross2, dot, sub},
    tolerance::COLUMN_RELATIVE,
};
use num_traits::{One, Signed, Zero};

#[derive(Clone, Debug)]
pub(crate) struct Tangency {
    pub line: String,
    pub guide: String,
    pub center: Point,
    pub radius: Q,
}

fn point(data: &Json, c: &Json, key: &str) -> Result<Point> {
    let i = c.field(key)?.number::<usize>()?;
    let p = data
        .field("points")?
        .items()?
        .get(i)
        .ok_or("missing tangent point")?;
    xy(p.field("pos")?)
}

// Check the infinite carriers here. Incidence on each finite segment
// and on a real, selected disk must still be established by the planner.
fn verify(data: &Json, line: &Json, center: &Point, radius: &Q) -> Result<()> {
    let a = point(data, line, "a")?;
    let b = point(data, line, "b")?;
    let v = sub(&b, &a);
    let vv = dot(&v, &v);
    if vv.is_zero() || !radius.is_positive() {
        return Err("degenerate tangent support");
    }
    let distance2 = cross2(&v, &sub(center, &a)).pow(2) / &vv;
    let eps = Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    );

    // |d-r| <= e min(length, r), squared twice with a sign guard.
    let budget = eps.pow(2) * vv.min(radius.pow(2));
    let residual = &distance2 + radius.pow(2) - &budget;
    if residual.is_positive()
        && residual.pow(2) > (Q::one() + Q::one()).pow(2) * distance2 * radius.pow(2)
    {
        return Err("declared tangency disagrees with sketch geometry");
    }
    Ok(())
}

pub(super) fn read(
    operation: &Json,
    prefix: &str,
    sketches: &BTreeMap<u64, &Json>,
) -> Result<(Vec<Tangency>, super::joins::Guides)> {
    let mut profile = super::joins::Guides::default();
    if operation.field("type")?.text()? != "extrude" {
        return Ok((vec![], profile));
    }
    let source = operation.field("sketch")?.number::<u64>()?;
    let data = sketches
        .get(&source)
        .ok_or("missing active sketch")?
        .field("sketch")?;
    let Ok(items) = data.field("constraints") else {
        return Ok((vec![], profile));
    };
    let curves = data.field("curves")?.items()?;
    let identity = |item: &Json| -> Result<String> {
        let id = item.field("id")?.text()?;
        if id.is_empty()
            || curves
                .iter()
                .filter(|x| x.field("id").and_then(Json::text) == Ok(id))
                .count()
                != 1
        {
            return Err("ambiguous tangent curve identity");
        }
        Ok(format!("{prefix}/sketch-{source}/{id}"))
    };
    let mut hints = vec![];
    let mut pairs = BTreeSet::new();
    for item in items.items()? {
        if item.field("type").and_then(Json::text) != Ok("tangent") {
            continue;
        }
        let get = |key| {
            curves
                .get(item.field(key)?.number::<usize>()?)
                .ok_or("missing tangent curve")
        };
        let (a, b) = (get("a")?, get("b")?);
        if std::ptr::eq(a, b) {
            return Err("self tangent constraint");
        }
        let kind = (a.field("type")?.text()?, b.field("type")?.text()?);
        if matches!(kind, ("arc", "line" | "arc") | ("line", "arc")) {
            if !a.field("construction")?.bool()? && !b.field("construction")?.bool()? {
                let mut keys = [identity(a)?, identity(b)?];
                for (id, curve) in keys.iter().zip([a, b]) {
                    if curve.field("type")?.text()? == "arc" {
                        profile.centres.insert(id.clone(), point(data, curve, "c")?);
                    }
                }
                keys.sort();
                profile.pairs.insert(keys);
            }
            continue;
        }
        let (line, circle) = match kind {
            ("line", "circle") => (a, b),
            ("circle", "line") => (b, a),
            _ => continue,
        };
        if line.field("construction")?.bool()? {
            continue;
        }
        let center = point(data, circle, "c")?;
        let radius = literal(circle.field("r")?)?;
        verify(data, line, &center, &radius)?;
        let (line, guide) = (identity(line)?, identity(circle)?);
        if pairs.insert((line.clone(), guide.clone())) {
            hints.push(Tangency {
                line,
                guide,
                center,
                radius,
            });
        }
    }
    Ok((hints, profile))
}
