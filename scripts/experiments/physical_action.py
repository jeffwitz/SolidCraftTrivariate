"""Private CPU transport for the leaf Q2 action and deterministic assembly."""

from contextlib import contextmanager
import os
import subprocess

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator


def pack(trans, moments, widths, material):
    maps, rows, spacing, active = [], [], [], []
    n = 0
    for (op, ids), m, h in zip(trans, moments, widths, strict=True):
        if ids.shape != (len(m), 27) or m.shape[1:] != (125,) or np.any(m[:, 0] < 0):
            raise ValueError("invalid THB action moments or incidence")
        keep = m[:, 0] != 0
        if not keep.any():
            continue
        nodes, idx = np.unique(ids[keep], return_inverse=True)
        if nodes[0] < 0 or nodes[-1] >= op.shape[0]:
            raise ValueError("unknown THB action coefficient")
        maps.append(op[nodes])
        rows.append(n + idx.reshape(-1, 27))
        n += len(nodes)
        active.append(m[keep])
        spacing.append(np.broadcast_to(1 / h, (keep.sum(), 3)))
    count = sum(map(len, active))
    threads = int(os.environ.get("SCT_THB_THREADS", "4"))
    if not 0 < count <= 80000 or threads < 1:
        raise ValueError("invalid THB action size or thread count")
    data = bytearray(np.array([min(threads, count), n, count], "<u4").tobytes())
    data.extend(np.array([material["young_mpa"], material["poisson"]], "<f8").tobytes())
    for group, dtype in ((spacing, "<f8"), (rows, "<u4"), (active, "<f8")):
        for array in group:
            data.extend(np.asarray(array, dtype=dtype).tobytes())
    return sparse.vstack(maps, format="csr"), data


@contextmanager
def worker(kernel, trans, moments, widths, material):
    if kernel is None:
        raise ValueError("matrix-free THB requires the Rust helper")
    lift, data = pack(trans, moments, widths, material)
    with subprocess.Popen(
        [kernel, "--thb-action"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    ) as proc:

        def apply(u):
            x = lift @ u.reshape(-1, 3)
            proc.stdin.write(x.astype("<f8", copy=False).tobytes())
            proc.stdin.flush()
            y = proc.stdout.read(x.nbytes)
            if len(y) != x.nbytes:
                raise BrokenPipeError()
            return (lift.T @ np.frombuffer(y, "<f8").reshape(x.shape)).ravel()

        try:
            proc.stdin.write(len(data).to_bytes(4, "little"))
            proc.stdin.write(data)
            del data
            yield apply
            proc.stdin.close()
            if proc.wait():
                raise BrokenPipeError()
        except BrokenPipeError as error:
            raise ValueError("THB action failed: " + proc.stderr.read().decode().strip()) from error
        finally:
            if proc.poll() is None:
                proc.kill()


def reduced(apply, P):
    def action(v):
        return P.T @ apply(P @ v)

    return LinearOperator((P.shape[1],) * 2, matvec=action, dtype=float)


def stencil(kernel, size, moments, ids, coef):
    threads = int(os.environ.get("SCT_THB_THREADS", "4"))
    if threads < 1:
        raise ValueError("invalid pilot thread count")
    data = bytearray(np.array([min(threads, len(ids)), size // 3, len(ids)], "<u4").tobytes())
    data.extend(ids.astype("<u4", copy=False).tobytes())
    data.extend(moments.astype("<f8", copy=False).tobytes())
    for block in np.split(coef, 9 * np.cumsum(np.arange(27, 1, -1)), axis=1):
        data.extend(block.astype("<f8", copy=False).tobytes())
    proc = subprocess.run([kernel, "--thb-stencil"], input=data, capture_output=True)
    if proc.returncode:
        raise ValueError("THB stencil failed: " + proc.stderr.decode().strip())
    rows = np.frombuffer(proc.stdout, dtype=[("i", "<u4"), ("j", "<u4"), ("v", "<f8", (3, 3))])
    if not np.isfinite(rows["v"]).all() or np.any(rows["j"] >= size // 3):
        raise ValueError("invalid THB stencil result")
    ptr = np.r_[0, np.cumsum(np.bincount(rows["i"], minlength=size // 3))].astype(np.int32)
    upper = sparse.bsr_matrix(
        (rows["v"].copy(), rows["j"].astype(np.int32), ptr), shape=(size, size)
    )
    return upper + upper.T
