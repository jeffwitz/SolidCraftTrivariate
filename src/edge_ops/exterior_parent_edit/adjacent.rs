//! Two adjacent orthogonal bottom/top chamfers are the intersection of two
//! half-spaces. Both bevels retain their original physical setbacks. On the
//! shared column the offsets are (a-z)+ and (b-z)+. Insert the contact for b
//! in the existing z law of a so that their intersection and both clipped end
//! faces are represented exactly.
use super::*;

pub(super) fn trimmed(
    source: &NurbsBody,
    all: &BTreeMap<String, Sector>,
    ids: &BTreeSet<String>,
) -> R<bool> {
    for id in ids {
        let p = source.parent(id).map_err(no)?;
        let s = &all[id];
        s.check_layout(p)?;
        let delta = |i| {
            let at = |t| point(p.controls[s.at(p, i, t, true)]);
            sub(&at(0), &at(p.shape[s.cap.axis] - 1))
        };
        if delta(0) != delta(p.shape[s.run] - 1) {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(super) struct Joint {
    low: bool,
    a: Q,
    // Parameter from the selected cap towards the far face; distinct from
    // the physical part of the layer consumed by the new chamfer.
    t: Q,
    breaks: Vec<Q>,
}
impl Joint {
    fn end(&self, f: &Frame) -> Q {
        if self.low {
            f.lo.clone()
        } else {
            f.hi.clone()
        }
    }
    fn distance(&self, f: &Frame, x: &Q) -> Q {
        if self.low {
            x - &f.lo
        } else {
            &f.hi - x
        }
    }
    pub(super) fn detect(
        body: &NurbsBody,
        all: &BTreeMap<String, Sector>,
        ids: &BTreeSet<String>,
        f: &Frame,
        b: &Q,
    ) -> R<Self> {
        let mut joint = None;
        for id in ids {
            let s = &all[id];
            let p = s.refined(body.parent(id).map_err(no)?)?;
            for i in [0, p.shape[s.run] - 1] {
                let coord = |t| f.coords(&point(p.controls[s.at(&p, i, t, true)]));
                let a = coord(0)[0].clone() - &coord(4)[0];
                if a.is_zero() {
                    continue;
                }
                let low = a.is_positive();
                if joint.is_some() || coord(4)[0] != (if low { &f.lo } else { &f.hi }).clone() {
                    return Err(no(
                        "multiple or nonterminal contacts on the exterior crease",
                    ));
                }
                joint = Some((low, a.abs()));
            }
        }
        let (low, a) = joint.ok_or_else(|| no("missing previous exterior chamfer contact"))?;
        if a >= f.depth || b >= &f.depth {
            return Err(refusal(
                RefusalCode::SizeExceedsLocalLimit,
                "chamfer reaches the far axial interface",
            ));
        }
        let half = Q::new(1.into(), 2.into());
        let t = if b <= &a {
            &half * b / &a
        } else {
            &half + &half * (b - &a) / (&f.depth - &a)
        };
        let mut breaks = vec![Q::zero(), a.clone(), b.clone(), f.depth.clone()];
        breaks.sort();
        breaks.dedup();
        Ok(Self { low, a, t, breaks })
    }
    pub(super) fn knot(&self, upper: bool) -> R<Ratio> {
        let t = if upper {
            Q::one() - &self.t
        } else {
            self.t.clone()
        };
        let r = crate::edge_ops::curved_volume::measure(&t)?;
        Ratio::new(r.numerator, r.denominator).map_err(no)
    }
    pub(super) fn material(&self, f: &Frame, h: &P) -> bool {
        self.distance(f, &h[0]) + &h[2] >= self.a
    }
    pub(super) fn supports_face(
        &self,
        f: &Frame,
        r: &DesignBoundaryRegion,
        b: &NurbsBody,
        all: &BTreeMap<String, Sector>,
    ) -> bool {
        let Some(s) = all.get(&r.region.parent_id) else {
            return false;
        };
        if r.region.axis != s.wall.axis || r.region.upper != s.wall.upper {
            return false;
        }
        let Ok(p) = b.parent(&s.wall.block) else {
            return false;
        };
        if p.shape[s.cap.axis] != 5 || p.degrees[s.cap.axis] != 2 {
            return false;
        }
        (0..p.shape[s.run]).all(|i| {
            (0..5).all(|t| {
                let q = f.coords(&point(p.controls[s.at(p, i, t, true)]));
                let x = self.distance(f, &q[0]);
                if t <= 2 {
                    x + q[2].clone() == self.a
                } else {
                    x.is_zero()
                }
            })
        })
    }
    pub(super) fn overlap(&self, b: &Q) -> Q {
        let m = self.a.clone().min(b.clone());
        &self.a * b * &m - (&self.a + b) * &m * &m / Q::from_integer(2.into())
            + &m * &m * &m / Q::from_integer(3.into())
    }
    fn levels(&self) -> Vec<Q> {
        let mut levels = vec![Q::zero()];
        for h in self.breaks.windows(2) {
            levels.push((&h[0] + &h[1]) / Q::from_integer(2.into()));
            levels.push(h[1].clone());
        }
        levels
    }
    fn check_column(
        &self,
        p: &NurbsVolume,
        s: &Sector,
        f: &Frame,
        i: usize,
        base: &P,
        joint: bool,
    ) -> R<()> {
        let weight = p.controls[s.at(p, i, 0, true)][3];
        let two = Q::from_integer(2.into());
        let used = if joint {
            self.a.clone()
        } else {
            &f.depth / &two
        };
        let zs = [
            Q::zero(),
            &used / &two,
            used.clone(),
            (&f.depth + &used) / &two,
            f.depth.clone(),
        ];
        for (t, z) in zs.iter().enumerate() {
            let h = p.controls[s.at(p, i, t, true)];
            let x = if joint {
                (self.a.clone() - z).max(Q::zero())
            } else {
                Q::zero()
            };
            let signed = if self.low { x } else { -x };
            if h[3] != weight
                || point(h) != std::array::from_fn(|k| &base[k] + &signed * &f.x[k] + z * &f.z[k])
            {
                return Err(no(
                    "the adjacent wall contact is not a symmetric linear chamfer",
                ));
            }
        }
        Ok(())
    }
    pub(super) fn edit(
        &self,
        body: &NurbsBody,
        s: &Sector,
        f: &Frame,
        selected: bool,
        b: &Q,
    ) -> R<Option<NurbsVolume>> {
        let source = s.refined(body.parent(&s.cap.block).map_err(no)?)?;
        let mut cols = vec![];
        for i in 0..source.shape[s.run] {
            let far = point(source.controls[s.at(&source, i, 4, true)]);
            let base = std::array::from_fn(|k| &far[k] - &f.depth * &f.z[k]);
            let [x, y, z] = f.coords(&base);
            if !z.is_zero() {
                return Err(no("non-uniform axial depth at adjacent crease"));
            }
            let end = x == f.lo || x == f.hi;
            if !selected && !(end && y.is_zero()) {
                continue;
            }
            if !y.is_zero() || !selected && i != 0 && i != source.shape[s.run] - 1 {
                return Err(no(
                    "exterior endpoint does not terminate at a perpendicular side",
                ));
            }
            let junction = x == self.end(f);
            self.check_column(&source, s, f, i, &base, junction)?;
            // Each terminal side must carry either the exact former bevel or
            // the opposite perpendicular support, across all of its spans.
            if !selected {
                for j in 0..source.shape[s.run] {
                    for t in 0..5 {
                        let q = f.coords(&point(source.controls[s.at(&source, j, t, true)]));
                        let required = if junction {
                            (&self.a - &q[2]).max(Q::zero())
                        } else {
                            Q::zero()
                        };
                        let d = if junction {
                            self.distance(f, &q[0])
                        } else {
                            (&q[0] - &x).abs()
                        };
                        if d != required {
                            return Err(no(
                                "an end wall departs from its certified bevel or plane",
                            ));
                        }
                    }
                }
            }
            cols.push((i, base, junction));
        }
        if cols.is_empty() {
            return Ok(None);
        }
        let prepared = source
            .insert_knot(s.cap.axis, self.knot(s.cap.upper)?, 2)
            .map_err(|_| {
                refusal(
                    RefusalCode::ArithmeticOverflow,
                    "cannot store the common axial bevel knot",
                )
            })?;
        let zs = self.levels();
        if zs.len() != prepared.shape[s.cap.axis] {
            return Err(no("the two contact spans require a different axial basis"));
        }
        let mut net: Vec<_> = prepared
            .controls
            .iter()
            .map(|h| h.map(|c| Q::from_integer(c.into())))
            .collect();
        for (i, base, junction) in cols {
            let w = net[s.at(&prepared, i, 0, true)][3].clone();
            for (t, z) in zs.iter().enumerate() {
                let x = if junction {
                    (&self.a - z).max(Q::zero())
                } else {
                    Q::zero()
                };
                let x = if self.low { x } else { -x };
                let y = (b - z).max(Q::zero());
                let index = s.at(&prepared, i, t, true);
                net[index] = std::array::from_fn(|k| {
                    if k == 3 {
                        w.clone()
                    } else {
                        (&base[k] + &x * &f.x[k] + &y * &f.y[k] + z * &f.z[k]) * &w
                    }
                });
            }
        }
        prepared
            .replace_controls_exact(&net)
            .map(Some)
            .map_err(|_| {
                refusal(
                    RefusalCode::ArithmeticOverflow,
                    "trimmed end exceeds native storage",
                )
            })
    }
}
