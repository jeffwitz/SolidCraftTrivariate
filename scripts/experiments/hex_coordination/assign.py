"""One selectable column per certified triple. Open edges are never variables."""

from math import prod
import numpy as np
from scipy import sparse
from scipy.optimize import milp, Bounds, LinearConstraint


def directions(link):
    (i, k, _), (j, axis, _), swap = link
    a = [t for t in range(3) if t != k]
    b = [t for t in range(3) if t != axis]
    return [(i, x, j, y) for x, y in zip(a, b[::-1] if swap else b)]


def mismatch(plan, links):
    return {
        f
        for f, link in links.items()
        if any(plan[i][x] != plan[j][y] for i, x, j, y in directions(link))
    }


def cost(plan):
    return sum(map(prod, plan.values()))


def model(menus, links):
    cols = {}
    prices = []
    for i, plans in menus.items():
        cols[i] = np.arange(len(prices), len(prices) + len(plans))
        prices.extend(map(prod, plans))
    n = len(prices) + len(links)
    child = np.r_[prices, np.zeros(len(links))]
    penalty = np.r_[np.zeros(len(prices)), np.ones(len(links))]
    row, col, val, lo, hi = [], [], [], [], []

    def add(idx, values, a, b):
        row.extend([len(lo)] * len(idx))
        col.extend(idx)
        val.extend(values)
        lo.append(a)
        hi.append(b)

    for ix in cols.values():
        add(ix, np.ones(len(ix)), 1, 1)
    options = {i: np.asarray(p).T for i, p in menus.items()}
    for flag, link in enumerate(links.values(), start=len(prices)):
        for i, x, j, y in directions(link):
            left, right = options[i][x], options[j][y]
            for k in sorted(set(left) | set(right))[:-1]:
                a = cols[i][left <= k]
                b = cols[j][right <= k]
                for s in (-1, 1):
                    add([*a, *b, flag], [s] * len(a) + [-s] * len(b) + [-1], -np.inf, 0)
    mat = sparse.coo_matrix((val, (row, col)), shape=(len(lo), n)).tocsc()
    return cols, child, penalty, LinearConstraint(mat, lo, hi)


def solve(menus, links, budget=None):
    cols, child, penalty, constraint = model(menus, links)
    constraints = [constraint]
    if budget is not None:
        constraints.append(LinearConstraint(child, -np.inf, budget))
    history = []
    chosen = None
    for k, obj in enumerate((penalty, child)):
        res = milp(
            obj,
            integrality=1 - penalty,
            bounds=Bounds(0, 1),
            constraints=constraints,
            options=dict(time_limit=120.0, mip_rel_gap=0.0),
        )
        history.append(dict(status=res.status, dual=res.mip_dual_bound, value=res.fun))
        if res.x is None:
            break
        chosen = {i: menus[i][np.argmax(res.x[idx])] for i, idx in cols.items()}
        count = len(mismatch(chosen, links))
        if (budget is not None and cost(chosen) > budget) or (
            k and count != history[0]["verified"]
        ):
            raise ValueError("infeasible assignment")
        actual = (count, cost(chosen))[k]
        if res.success and abs(res.fun - actual) > 1e-5:
            raise ValueError("objective mismatch")
        history[-1]["verified"] = actual
        if not res.success:
            break
        constraints.append(LinearConstraint(penalty, -np.inf, count))
    return chosen, history
