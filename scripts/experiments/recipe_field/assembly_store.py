"""Private disposable arrays, committed together only on successful study exit."""

from contextlib import contextmanager, closing
from hashlib import sha256
import os
from pathlib import Path
import platform
import sqlite3
import stat
import sys

import numpy as np
import scipy


# Leave headroom for overflow pages, indices and row headers. The rollback
# journal is temporary and can require up to another database's worth of disk.
LIMIT = 12 * 1024**3


def implementation():
    info = (
        sys.version,
        sys.byteorder,
        platform.machine(),
        np.__version__,
        scipy.__version__,
        np.show_config(mode="dicts"),
        tuple(
            os.getenv(k)
            for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        ),
    )
    h = sha256(repr(info).encode())
    for module in ("assembly_store", "shared_assembly", "elastic", "maps", "space"):
        h.update(sha256(Path(__file__).with_name(module + ".py").read_bytes()).digest())
    return h.digest()


def checked_file(folder):
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    st = folder.lstat()
    if not stat.S_ISDIR(st.st_mode) or st.st_uid != os.getuid() or st.st_mode & 0o077:
        raise ValueError("Assembly cache requires a private local directory")
    db = folder / "integrals.sqlite"
    if not db.is_symlink() and not db.exists():
        db.touch(mode=0o600, exist_ok=False)
    st = db.lstat()
    if (
        not stat.S_ISREG(st.st_mode)
        or st.st_uid != os.getuid()
        or st.st_mode & 0o077
        or st.st_nlink != 1
    ):
        raise ValueError("Expected a private assembly file")
    return db


@contextmanager
def store(folder, *, limit=LIMIT):
    """One writer. Never store a field, a chart, a factor or a Python object."""
    with closing(sqlite3.connect(checked_file(folder))) as db:
        size = db.execute("PRAGMA page_size").fetchone()[0]
        if (
            db.execute(f"PRAGMA max_page_count={limit // size}").fetchone()[0] * size
            > limit
        ):
            raise ValueError("Oversize assembly cache")
        with db:
            db.execute("BEGIN IMMEDIATE")
            db.execute(
                "CREATE TABLE IF NOT EXISTS blocks (key BLOB UNIQUE, digest BLOB, data BLOB)"
            )
            yield Blocks(db, limit * 3 // 4)


class Blocks:
    def __init__(self, db, capacity):
        self.db = db
        self.capacity = capacity
        self.salt = implementation()
        self.used = db.execute(
            "SELECT coalesce(sum(length(data)),0) FROM blocks"
        ).fetchone()[0]

    def read(self, key, dtype, count=None):
        entry = self.db.execute(
            "SELECT digest, data FROM blocks WHERE key=?", (key,)
        ).fetchone()
        if entry is None:
            return None
        signature, data = entry
        h = sha256(key)
        h.update(data)
        if h.digest() != signature:
            raise ValueError("Corrupt assembly record; discard the private cache")
        a = np.frombuffer(data, dtype=dtype)
        if (count is not None and len(a) != count) or not np.isfinite(a).all():
            raise ValueError("Invalid assembly array")
        return a

    def write(self, key, array):
        if (
            array.dtype not in (np.int32, np.int64, np.float64)
            or not np.isfinite(array).all()
        ):
            raise ValueError("Invalid assembly values")
        data = memoryview(np.ascontiguousarray(array)).cast("B")
        if len(data) > self.capacity:
            return
        while self.used + len(data) > self.capacity:
            batch = self.db.execute(
                "SELECT rowid, length(data) FROM blocks ORDER BY rowid LIMIT 256"
            ).fetchall()
            self.db.execute("DELETE FROM blocks WHERE rowid<=?", (batch[-1][0],))
            self.used -= sum(size for _, size in batch)
        h = sha256(key)
        h.update(data)
        inserted = self.db.execute(
            "INSERT OR IGNORE INTO blocks VALUES (?,?,?)", (key, h.digest(), data)
        )
        self.used += inserted.rowcount * len(data)


def worker_store():
    # Never accept a cache path from a model, archive, job or plugin request.
    return store(Path.home() / ".cache/solidcraft-trivariate/thb-assembly")
