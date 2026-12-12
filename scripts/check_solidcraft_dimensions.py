"""Check SolidCraft's parameter graph and FieldCraft's detached replay on a linked pocket."""

from pathlib import Path
from random import Random
import sys
import tempfile
import fieldcraft_study as editor
from solidcraft_dimensions import parameters, drivers


def check(path):
    digest = editor.sha256(path)
    folder = editor.new_study(path)
    settings = editor.read_json(folder / "settings.json")
    controls = {item["key"]: item for item in settings["dimensions"]}
    assert "iga_profondeur_1" not in controls
    host = parameters(path)
    assert host["iga_profondeur_1"]["uses"] == ["iga_hauteur"]
    for row in host.values():
        row["favorite"] = False
    assert drivers(host, host) == []
    rng = Random(20261212)
    for count in range(50):
        h = rng.randrange(5500, 8500) / 1000
        controls["iga_hauteur"]["value"] = h
        mode = "preview" if count else "solve"
        result = editor.execute(folder, settings, mode)
        run = Path(result["path"]).parent
        feature = editor.read_json(run / "feature.json")
        dims = {v["key"]: v["value"] for v in editor.dimensions(feature)}
        assert dims["height_mm"] == h and dims["0.depth"] == h / 4
        assert len(feature["body"]["parents"]) == 5
        assert editor.sha256(path) == digest
    print("50 linked SolidCraft variants and one detached Rust solve passed")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=editor.ROOT / "target") as work:
        editor.STORE = Path(work)
        check(Path(sys.argv[1]).resolve())
