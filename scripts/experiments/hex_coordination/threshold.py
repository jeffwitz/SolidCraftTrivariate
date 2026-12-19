"""Equivalent ordered log-count formulation for the frozen bounded menus."""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import Bounds, LinearConstraint, milp
from assign import directions, mismatch, cost

STATES = list(product(range(5), repeat=3))
INTERVALS = [(i, j) for i in range(5) for j in range(i, 5)]


def mask(box):
    return sum(
        1 << j
        for j, t in enumerate(STATES)
        if all(a <= v <= b for v, (a, b) in zip(t, box))
    )


@lru_cache(None)
def boxes():
    return [(mask(b), b) for b in product(INTERVALS, repeat=3)]


@lru_cache(None)
def forbidden(choices):
    allowed = sum(
        1 << i for i, t in enumerate(STATES) if tuple(2**j for j in t) in choices
    )
    uncovered = ((1 << len(STATES)) - 1) ^ allowed
    excluded = [(m, b) for m, b in boxes() if not (m & allowed)]
    result = []
    while uncovered:
        m, b = max(excluded, key=lambda item: (item[0] & uncovered).bit_count())
        uncovered &= ~m
        result.append(b)
    # Full truth-table check, independently of the optimizer.
    union = 0
    for b in result:
        union |= mask(b)
    if union & allowed or len(choices) + union.bit_count() != len(STATES):
        raise ValueError("domain mismatch")
    return result


def formulation(menus, links):
    n = len(menus)
    m = 13 * n + len(links)
    bits = {
        i: np.arange(12 * j, 12 * (j + 1)).reshape(3, 4) for j, i in enumerate(menus)
    }
    rows = []
    cols = []
    coeff = []
    rhs = []

    def add(idx, values, cap):
        rows.extend([len(rhs)] * len(idx))
        cols.extend(idx)
        coeff.extend(values)
        rhs.append(cap)

    for j, (i, opts) in enumerate(menus.items()):
        ids = bits[i]
        for axis in ids:
            for a, b in zip(axis, axis[1:]):
                add([a, b], [-1, 1], 0)
        for box in forbidden(tuple(map(tuple, opts))):
            positive = [axis[a - 1] for axis, (a, b) in zip(ids, box) if a > 0]
            negative = [axis[b] for axis, (a, b) in zip(ids, box) if b < 4]
            add(
                positive + negative,
                [1] * len(positive) + [-1] * len(negative),
                len(positive) - 1,
            )
        # At integer s = sum(bits), the largest secant through consecutive
        # values of 2**s is exactly the product of child counts.
        for k in range(6):
            add([*ids.flat, 12 * n + j], [2**k] * 12 + [-1], (k - 1) * 2**k)
    for flag, link in enumerate(links.values(), 13 * n):
        for i, k, j, y in directions(link):
            for a, b in zip(bits[i][k], bits[j][y]):
                add([a, b, flag], [1, -1, -1], 0)
                add([a, b, flag], [-1, 1, -1], 0)
    matrix = coo_matrix((coeff, (rows, cols)), shape=(len(rhs), m)).tocsc()
    return bits, LinearConstraint(matrix, -np.inf, rhs)


def solve(menus, links, budget=None):
    n = len(menus)
    m = 13 * n + len(links)
    bits, con = formulation(menus, links)
    integer = np.zeros(m)
    integer[: 12 * n] = 1
    prices = np.zeros(m)
    prices[12 * n : 13 * n] = 1
    penalty = 1 - integer - prices
    constraints = [con]
    if budget is not None:
        constraints.append(LinearConstraint(prices, -np.inf, budget))
    history = []
    chosen = None
    for k, obj in enumerate((penalty, prices)):
        res = milp(
            obj,
            integrality=integer,
            bounds=Bounds(0, 1 + 63 * prices),
            constraints=constraints,
            options=dict(time_limit=120.0, mip_rel_gap=0.0),
        )
        history.append(dict(status=res.status, dual=res.mip_dual_bound, value=res.fun))
        if res.x is None:
            break
        chosen = {
            i: (2 ** np.rint(res.x[v].sum(1)).astype(int)).tolist()
            for i, v in bits.items()
        }
        if any(tuple(t) not in map(tuple, menus[i]) for i, t in chosen.items()):
            raise ValueError("membership")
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
