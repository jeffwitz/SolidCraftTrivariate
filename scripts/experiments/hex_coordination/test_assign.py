import unittest
from itertools import product
import random
from math import prod
from assign import solve, cost, mismatch
from experiment import propagation


class Check(unittest.TestCase):
    def test_compact(self):
        from threshold import solve as other

        self.test_seeded(other)

    def test_seeded(self, solve=solve):
        rng = random.Random(241219)
        opts = list(product([1, 2], repeat=3))
        for trial in range(50):
            menus = {i: rng.sample(opts, 3) for i in range(4)}
            links = {
                i: ((i, 0, 1), ((i + 1) % 4, 0, 0), rng.choice([True, False]))
                for i in range(4)
            }
            budget = sum(min(map(prod, m)) for m in menus.values()) + trial % 8

            def score(v):
                diff = 0
                for (i, *_), (j, *_), flip in links.values():
                    diff += (
                        v[i][1:] != (v[j][2], v[j][1]) if flip else v[i][1:] != v[j][1:]
                    )
                return diff, sum(map(prod, v))

            expect = min(
                score(v)
                for v in product(*menus.values())
                if sum(map(prod, v)) <= budget
            )
            plan, steps = solve(menus, links, budget)
            self.assertEqual((len(mismatch(plan, links)), cost(plan)), expect)
            self.assertEqual([s["status"] for s in steps], [0, 0])

    def test_empty_budget(self):
        self.assertIsNone(solve({0: [(1, 1, 1)]}, {}, 0)[0])

    def test_path(self):
        links = {i: ((i, 0, 1), (i + 1, 0, 0), False) for i in range(3)}
        d = dict(
            centres=[[i, 0, 0] for i in range(4)],
            faces=[[i + 0.5, 0, 0] for i in range(3)],
            diag=4,
        )
        p = {i: (1, 2, 1) for i in range(4)}
        rows = propagation(p, {**p, 3: (1, 1, 1)}, links, set(), d)
        self.assertEqual(len(rows), 1)
        self.assertEqual((rows[0]["hops"], rows[0]["span"], rows[0]["mm"]), (3, 3, 3))
