"""Engineering regressions for topology vs fixed-position equality."""

from collections import Counter
from copy import deepcopy
from dataclasses import replace
from itertools import product
import random
import unittest

from cross_connectivity import compare, matches, sheets, splice, signature
from cross_incidence import incidence, permutation, BITS
from cross_native import encode
from test_cross_native import moved, pack, seeded


def classify(key):
    return ("sweep",), key[0], 0


def snapshot(blocks):
    return incidence(pack(blocks)[0], blocks, classify)


def unwitness(runs):
    return {i + t: j + t for i, j, n in runs for t in range(n)}


def rectangle(length):
    # Two independent rows, linked transversely. All interior columns are twins.
    # Synthetic incidence only, no CAD construction or claim of geometric admission.
    from cross_incidence import Cell, IDENTITY

    result = {}
    for i, j in product(range(length), range(2)):
        k = 2 * i + j
        links = (
            None if i == 0 else (k - 2, 1, IDENTITY),
            None if i == length - 1 else (k + 2, 0, IDENTITY),
            None if j == 0 else (k - 1, 3, IDENTITY),
            None if j == 1 else (k + 1, 2, IDENTITY),
            None,
            None,
        )
        skin = tuple(("outer", f) if v is None else None for f, v in enumerate(links))
        result[k] = Cell(links, skin, j, (2, 2, 2), "constant", ("lane",), i, 0)
    return result


def reconnect(cells, i, side, other):
    links = list(cells[i].links)
    links[side] = other
    cells[i] = replace(cells[i], links=tuple(links))


class Connectivity(unittest.TestCase):
    def test_motion_and_order(self):
        for seed in range(50):
            rng = random.Random(seed)
            before = list(seeded(rng))
            after = moved(before)
            rng.shuffle(after)
            a = snapshot(before)
            body, _ = pack(after)
            names = {p["id"]: str(i) for i, p in enumerate(reversed(body["parents"]))}
            for p in body["parents"]:
                p["id"] = names[p["id"]]
            for t in body["interfaces"]:
                for face in (t["first"], t["second"]):
                    face["parent"] = names[face["parent"]]
            for t in body["boundary_regions"]:
                face = t["region"]
                face["parent"] = names[face["parent"]]
            for v in ("parents", "interfaces", "boundary_regions"):
                rng.shuffle(body[v])
            b = incidence(body, after, classify)
            out = compare(a, b)
            self.assertTrue(all(out["parents"].values()))
            (witness,) = out["fine"]
            self.assertFalse(witness["changes"])
            order = {c.key: i for i, c in enumerate(after)}
            self.assertEqual(
                unwitness(witness["cell_runs"]),
                {i: order[c.key] for i, c in enumerate(before)},
            )

    def test_corrupt_native(self):
        blocks = list(seeded(random.Random(45)))
        body = pack(blocks)[0]
        for edit in (
            lambda x: x["interfaces"].pop(),
            lambda x: x["boundary_regions"].append(x["boundary_regions"][0]),
            lambda x: x["interfaces"][0]["orientation"].update(swap=True),
            lambda x: x["parents"].pop(),
        ):
            b = deepcopy(body)
            edit(b)
            before = encode(b)
            with self.assertRaises(ValueError):
                incidence(b, blocks, classify)
            self.assertEqual(encode(b), before)

    def test_square_group(self):
        square = set()
        for swap, x, y in product((False, True), repeat=3):
            p = permutation(swap, x, y)
            for i, (r, c) in enumerate(BITS):
                q = (r ^ x, c ^ y)
                self.assertEqual(BITS[p[i]], q[::-1] if swap else q)
            square.add(p)
        self.assertEqual(len(square), 8)

    def test_distinct_attributes(self):
        a = rectangle(4)
        for name, val, reason in [
            ("degree", (3, 2, 2), "degree"),
            ("weights", "varying", "weights"),
            ("constructor", ("turn",), "constructor"),
            ("parent", 4, "parent_partition"),
            ("skin", ((*a[0].skin[0], "different entity"), *a[0].skin[1:]), "owners"),
        ]:
            b = {**a, 0: replace(a[0], **{name: val})}
            self.assertEqual(compare(a, b)["fine"][0]["changes"], {reason: 1})
        b = {**a, 0: replace(a[0], kind="other")}
        self.assertFalse(compare(a, b)["fine"])

    def test_rewire(self):
        from cross_incidence import IDENTITY

        a = rectangle(4)
        b = a.copy()
        for i, j in [(2, 5), (3, 4)]:
            reconnect(b, i, 1, (j, 0, IDENTITY))
            reconnect(b, j, 0, (i, 1, IDENTITY))
        self.assertEqual(
            Counter(map(signature, a.values())), Counter(map(signature, b.values()))
        )
        self.assertFalse(list(matches(a, b)))
        b = a.copy()
        reconnect(b, 0, 1, (2, 0, IDENTITY[::-1]))
        reconnect(b, 2, 0, (0, 1, IDENTITY[::-1]))
        self.assertFalse(compare(a, b)["fine"])

    def test_sheet(self):
        a, b = rectangle(4), rectangle(3)
        result = compare(a, b)
        self.assertEqual(result["fine"], [])
        self.assertEqual(set(result["sheets"]), {1, 2})
        self.assertEqual(result["same_parent_merges"], [(1, 2)])
        for item in result["sheets"].values():
            self.assertEqual(item["spliced"], 2)
            self.assertFalse(item["witnesses"][0]["changes"])
        self.assertEqual(compare(b, a)["sheets"], result["sheets"])
        self.assertIsNone(splice(a, {2}))
        self.assertIsNone(splice(a, sheets(a)[0]))
        # Same size difference, but no complete sheet may be spliced.
        for i in (2, 4):
            a[i] = replace(a[i], sweep=None)
        self.assertFalse(compare(a, b)["sheets"])

    def test_sheet_not_a_copy(self):
        a, b = rectangle(4), rectangle(3)
        a[2] = replace(a[2], constructor=("different",))
        out = compare(a, b)
        self.assertEqual(out["same_parent_merges"], [])
        self.assertEqual(
            out["sheets"][2]["witnesses"][0]["changes"], {"constructor": 1}
        )
        self.assertFalse(out["sheets"][1]["witnesses"][0]["changes"])
