"""Exercise the detached editor against real native revisions and the local binaries."""

from random import Random
from tempfile import TemporaryDirectory
from pathlib import Path
import math
import sys
import fieldcraft_study as editor


def check(source, solve):
    digest = editor.sha256(source)
    folder = editor.new_study(source)
    data = editor.read_json(folder / "settings.json")
    rng = Random(20261212)
    for i in range(50):
        current = editor.read_json(folder / "settings.json")
        current["dimensions"][1]["value"] = rng.randrange(1000, 1900) / 1000
        current["dimensions"][0]["value"] = rng.randrange(5500, 8900) / 1000
        current["young"] = rng.randrange(50000, 210000)
        current["traction"] = [0.0, 0.0, -rng.randrange(1, 10)]
        job = editor.job_for(current, current["faces"])
        assert job["material"]["young_mpa"] == current["young"]
        path = Path(editor.execute(folder, current, "preview")["path"])
        actual = editor.read_json(path.parent / "feature.json")
        assert editor.dimensions(actual) == current["dimensions"]
        assert (
            actual["body_digest"]
            != editor.read_json(folder / "source.json")["body_digest"]
        )
        assert path.stat().st_size > 0
    for changes in (
        dict(loaded=data["fixed"]),
        dict(nu=0.5),
        dict(fixed="missing"),
        dict(traction=[0] * 3),
        dict(order=0),
    ):
        try:
            editor.job_for(data | changes, data["faces"])
        except ValueError:
            continue
        raise AssertionError(changes)
    try:
        editor.execute(folder, data | dict(digest="stale"), "preview")
    except ValueError:
        pass
    else:
        raise AssertionError("stale revision admitted")
    if solve:

        def energy(scale):
            result = editor.execute(
                folder, data | dict(young=data["young"] * scale), "solve"
            )
            path = Path(result["path"])
            assert path.is_file()
            return editor.read_json(path.parent / "receipt.json")["energy_n_mm"]

        assert math.isclose(energy(1), 2 * energy(2), rel_tol=1e-7)
    assert editor.sha256(source) == digest
    print("50 native variants, 6 refusals and source preservation passed", source)


if __name__ == "__main__":
    with TemporaryDirectory(dir=editor.ROOT / "target") as work:
        editor.STORE = Path(work)
        check(editor.ROOT / "tests/regressions/pocket_source_domain/compact.json", True)
        for arg in sys.argv[1:]:
            check(Path(arg).resolve(), False)
