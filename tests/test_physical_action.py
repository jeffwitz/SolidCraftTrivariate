"""Independent quadrature checks on physical displacement gradients and elasticity."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from itertools import product
import os
import subprocess
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
import physical_action as action
import physical_adapt as ad
import physical_grid as pg
import physical_hierarchy as hi
import physical_multigrid as mg
import physical_prisms as prisms
import physical_thb as mech
import physical_thb_integration as rule
from sparse_spd import Session
from test_physical_thb import part
from test_physical_moments import HELPER, layouts


def problem(seed, moved, notch=True):
    body, cells, job, origin, axes, size, alpha = part(seed, moved, notch)
    cells, frame = pg.prepare_grid(body, cells, job, 3, 6, 0.001)
    return body, cells, job, frame, size, alpha


def level(frame):
    n = frame["n"]
    band = np.indices(n)[0] < 2
    masks = [np.ones(n, bool), hi.split(band, [2, 2, 2])]
    return masks, hi.leaves(masks)


def relative(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


@unittest.skipUnless(HELPER.is_file(), "build --example physical-grid-cells")
class PhysicalAction(unittest.TestCase):
    def test_operator_against_pointwise_virtual_work(self):
        for seed, moved in product(range(50), [False, True]):
            with self.subTest(seed=seed, moved=moved):
                body, cells, job, frame, size, alpha = problem(seed, moved)
                rng = np.random.default_rng(seed)
                mat = job["material"]
                mat["poisson"] = rng.uniform(-0.2, 0.44)
                masks, lay = level(frame)
                trans, sites = mech.transform(frame, masks, lay)
                moments, count = rule.native_moments(cells, frame, lay, 6, lay["offsets"], HELPER)
                ms = np.split(moments, lay["offsets"][1:-1])
                widths = frame["h"] / lay["scales"]
                u = rng.normal(size=sites.shape)
                v = rng.normal(size=sites.shape)
                with action.worker(HELPER, trans, ms, widths, mat) as apply:
                    f = apply(u.ravel())
                    g = apply(v.ravel())
                    self.assertLess(
                        np.linalg.norm(apply(np.ones(u.size))) / np.linalg.norm(f), 1.0e-12
                    )
                self.assertLess(abs(u.ravel() @ g - v.ravel() @ f) / (u.ravel() @ f), 1.0e-12)
                # Independent pointwise integration, including relative cut volumes.
                value = 0.0
                for x, w in rule.panels(cells[0], frame, lay, 6):
                    depth, row, coords = rule.locate_leaf(frame, lay, x)
                    for d, (op, ids) in enumerate(trans):
                        take = depth == d
                        idx = ids[row[take]]
                        _, grad = pg.shapes(coords[take], widths[d])
                        gu = (op @ u)[idx].transpose(0, 2, 1) @ grad
                        gv = (op @ v)[idx].transpose(0, 2, 1) @ grad
                        eps = (gu + gu.transpose(0, 2, 1)) * 0.5
                        nu = mat["poisson"]
                        sigma = (
                            mat["young_mpa"]
                            / (1 + nu)
                            * (
                                eps
                                + np.trace(eps, axis1=1, axis2=2)[:, None, None]
                                * np.eye(3)
                                * nu
                                / (1 - 2 * nu)
                            )
                        )
                        value += w[take] @ (sigma * gv).sum((1, 2))
                self.assertLess(abs(v.ravel() @ f - value) / (u.ravel() @ f), 2.0e-11)
                for d, ((op, ids), m) in enumerate(zip(trans, ms)):
                    local = mech.local_frame(frame, d, lay["scales"])
                    native = pg.assemble(local, mat, m, ids, stencil=True, kernel=HELPER)
                    original = pg.assemble(local, mat, m, ids, stencil=True)
                    self.assertLess(
                        np.linalg.norm((native - original).data) / np.linalg.norm(original.data),
                        1.0e-12,
                    )

    def test_thread_reproducibility_and_bad_buffers(self):
        b, c, j, f, *_ = problem(1, True)
        masks, lay = level(f)
        trans, sites = mech.transform(f, masks, lay)
        m, _ = rule.native_moments(c, f, lay, 6, lay["offsets"], HELPER)
        ms = np.split(m, lay["offsets"][1:-1])
        rng = np.random.default_rng(42)
        u = rng.normal(size=sites.size)
        data = []
        for workers in ("1", "4"):
            with patch.dict(os.environ, SCT_THB_THREADS=workers):
                with action.worker(
                    HELPER, trans, ms, f["h"] / lay["scales"], j["material"]
                ) as apply:
                    data.append(apply(u))
        np.testing.assert_array_equal(*data)
        bad = [x.copy() for x in ms]
        bad[0][0, 0] = -1
        with self.assertRaises(ValueError):
            action.pack(trans, bad, f["h"] / lay["scales"], j["material"])
        with self.assertRaisesRegex(ValueError, "THB action failed"):
            with action.worker(
                HELPER, trans, ms, f["h"] / lay["scales"], dict(j["material"], poisson=0.5)
            ) as apply:
                apply(u)
        for command in ("--thb-action", "--thb-stencil"):
            p = subprocess.run([HELPER, command], input=b"\x00", capture_output=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertFalse(p.stdout)

    def test_transfer_schwarz_and_adaptive_controls(self):
        for seed, moved in product(range(50), [False, True]):
            with self.subTest(seed=seed, moved=moved), redirect_stdout(StringIO()):
                b, c, j, f, *_ = problem(seed, moved)
                masks, lay = level(f)
                raw = []
                trans, sites = hi.transform(f, masks, lay, raw)
                ms, fs, n = rule.integrate(b, c, f, lay, j, 6, kernel=HELPER)
                ratio, load = mech.support(f, ms, fs, trans, lay["scales"])
                E = mech.constraints(sites, ratio, load, 0.001)
                T, free = mg.transfer(
                    f,
                    sites,
                    trans,
                    raw,
                    ms,
                    fs,
                    lay["scales"],
                    0.001,
                    ratio,
                    E,
                    mech.support,
                    mech.constraints,
                )
                self.assertLess(T.shape[1], T.shape[0])
                # Partition-of-unity coverage after symmetric overlap rescaling.
                identity = sparse.eye(3 * free.sum(), format="csr")
                S = mg.blocks(identity, sites[free], ratio[free])
                self.assertLess(np.linalg.norm((S - identity).data), 1.0e-12)

    def test_replay_with_and_without_coarse_space(self):
        for moved in [True, False]:
            b, c, j, *_ = part(11, moved)
            j["order"] = 10
            old = deepcopy((b, c, j))
            results = []
            for mode in ("symbolic", "matrix-free", "two-level"):
                with (
                    patch.dict(
                        os.environ,
                        SCT_THB_DIRECT="scipy",
                        SCT_THB_REUSE=mode,
                        SCT_THB_STENCIL="rust" if mode != "symbolic" else "numpy",
                    ),
                    redirect_stdout(StringIO()),
                ):
                    r = ad.solve(b, c, j, 3, 10, 1, 90000, kernel=HELPER, schedule="check-order")
                    self.assertEqual(r["matrix_free"], mode != "symbolic")
                    self.assertLess(r["relative_residual"], 1e-8)
                    results.append(np.asarray(r["coefficients"]))
            for u in results[1:]:
                self.assertLess(relative(u, results[0]), 1e-8)
            self.assertEqual(old, (b, c, j))


class Products(unittest.TestCase):
    def test_exact_axis_check_and_monomials(self):
        for seed, moved in product(range(50), [False, True]):
            with (
                self.subTest(seed=seed, moved=moved),
                redirect_stdout(StringIO()),
                patch.dict(os.environ, SCT_THB_INTEGRATION="product"),
            ):
                for notch in (False, True):
                    b, c, j, f, size, alpha = problem(seed, moved, notch)
                    f["axes"] = np.rint(f["axes"])
                    parent = b["parents"][0]
                    self.assertEqual(
                        len(list(prisms.factors(parent, f["axes"]))), 1 if notch else 3
                    )
                    lay = list(layouts(f))[-1]
                    m, n = rule.volume_rule(b, c, f, lay, 10, lay["offsets"], None, None)
                    self.assertAlmostEqual(m[:, 0].sum() / np.prod(size), 1 - alpha / 3, places=11)
                    if notch:
                        self.assertGreater(n, 0)
                        sub, _ = rule.volume_rule(
                            b, c, f, lay, 10, lay["offsets"], None, None, subset=True
                        )
                        self.assertLessEqual((sub - m).max(), 1.0e-13)
                    else:
                        self.assertEqual(n, 0)
                        vol = np.prod(f["h"] / lay["scales"][lay["levels"]], axis=1)
                        p = np.prod(list(product(range(1, 6), repeat=3)), axis=1)
                        np.testing.assert_allclose(
                            m / vol[:, None], np.ones_like(m) / p, atol=2e-13
                        )
                    parent["controls"][0][3] = np.nextafter(1.0, 2.0)
                    self.assertFalse(list(prisms.factors(parent, f["axes"])))

    def test_reject_stale_space_and_invalid_rule(self):
        with (
            patch.dict(os.environ, SCT_THB_REUSE="matrix-free", SCT_THB_DIRECT="scipy"),
            Session() as solver,
        ):
            grid = object()
            x = sparse.eye(6, format="csr")
            solver.solve(x, np.ones(6), grid, x)
            self.assertTrue(solver.can_apply(grid, x))
            self.assertFalse(solver.can_apply(object(), x))
            self.assertFalse(solver.can_apply(grid, 2 * x))
            old = sparse.vstack([x, sparse.csr_matrix((2, 6))], format="csr")
            solver.solve(x, np.ones(6), grid, old)
            active = sparse.vstack([x, (x[0] + x[2]) * 0.5, x[0] * 0], format="csr")
            active.eliminate_zeros()
            self.assertTrue(solver.can_apply(grid, active))
            self.assertFalse(solver.can_apply(grid, sparse.vstack([x, x[2], x[0] * 0])))
            self.assertFalse(solver.can_apply(grid, active[[1, 0, 2, 3, 4, 5, 6, 7]]))
            solver.solve(x, np.ones(6), grid, active)
            self.assertTrue(solver.can_apply(grid, old))
            changed = active.copy()
            changed.data[-1] += 0.125
            self.assertFalse(solver.can_apply(grid, changed))
        with patch.dict(os.environ, SCT_THB_INTEGRATION="unsafe"), self.assertRaises(ValueError):
            rule.product_rule()
