//! An edge may be bounded by a previously generated face. Only the
//! outer separator divides the edge. A generated plane retains the
//! identities and the directions of its two original supports.
use super::*;

pub(super) type Side = (String, String);

pub(super) fn split(s: &str) -> Result<[&str; 2]> {
    // Unrelated face labels (for instance names of sketch curves)
    // can contain opaque punctuation. Keep their original grammar.
    if !s.contains(":blend(") {
        let (a, b) = s.split_once('|').ok_or("missing incident face names")?;
        if b.contains('|') {
            return Err("ambiguous incident faces");
        }
        return Ok([a, b]);
    }
    let (mut depth, mut sep) = (0, None);
    for (i, c) in s.char_indices() {
        match (c, depth) {
            ('(', 0) => depth = 1,
            (')', 1) => depth = 0,
            ('(' | ')', _) => return Err("unsupported incident face nesting"),
            ('|', 0) => {
                if sep.replace(i).is_some() {
                    return Err("ambiguous incident faces");
                }
            }
            _ => {}
        }
    }
    let i = sep.ok_or("missing incident face names")?;
    if depth != 0 {
        return Err("open incident face name");
    }
    Ok([&s[..i], &s[i + 1..]])
}

pub(super) fn parse(text: &str) -> Result<Side> {
    let (id, role) = text
        .strip_prefix('F')
        .and_then(|s| s.split_once(':'))
        .ok_or("missing incident operation")?;
    let op = format!(
        "feature-{}",
        id.parse::<u64>()
            .map_err(|_| "invalid incident operation")?
    );
    let role = role.split('#').next().unwrap_or_default();
    if role.is_empty() {
        return Err("missing incident face");
    }
    Ok((op, role.to_owned()))
}

pub(super) fn sides(role: &str) -> Result<[Side; 2]> {
    let inner = role
        .strip_prefix("blend(")
        .and_then(|t| t.strip_suffix(')'))
        .ok_or("unsupported generated face")?;
    let [a, b] = split(inner)?;
    let pair = [parse(a)?, parse(b)?];
    if inner.contains('#') || pair.iter().any(|(_, r)| context::plane(r).is_none()) {
        return Err("generated face needs two unambiguous plane names");
    }
    Ok(pair)
}

pub(super) fn rotate(role: &mut String, order: [usize; 3], flip: [bool; 3]) {
    let map = |name: &str| {
        let (axis, high) = context::plane(name)?;
        let i = order.iter().position(|a| *a == axis)?;
        Some(format!(
            "{}{}",
            if high ^ flip[i] { '+' } else { '-' },
            ["x", "y", "z"][i]
        ))
    };
    if let Some(new) = map(role) {
        *role = new;
    } else if let Ok(pair) = sides(role) {
        let [a, b] = pair.map(|(op, r)| {
            format!(
                "F{}:{}",
                op.trim_start_matches("feature-"),
                map(&r).unwrap_or(r)
            )
        });
        *role = format!("blend({a}|{b})");
    }
}
