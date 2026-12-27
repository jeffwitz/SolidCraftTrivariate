"""Cross-check the serialized decks against the frozen results and export CSV."""

import csv
import json
from pathlib import Path
import sys


def main(folder, independent):
    with open(independent) as stream:
        checks = list(csv.DictReader(stream))
    by_name = {r["deck"]: r for r in checks}
    assert len(by_name) == len(checks)
    writer = None
    for stage in ("development", "reserved"):
        for line in (folder / (stage + ".jsonl")).read_text().splitlines():
            record = json.loads(line)
            if "error" in record:
                raise RuntimeError(record)
            deck = "{name}-{mm}mm-hex{order}.inp".format(**record)
            check = by_name.pop(deck)
            assert int(check["free_faces"]) == record["exterior"]
            for key in ("open_edges", "coincident_nodes", "wrong_midpoints"):
                assert int(check[key]) == 0, (deck, key)
            assert record["interior"] * 2 + record["exterior"] == 6 * record["cells"]
            if writer is None:
                writer = csv.DictWriter(
                    sys.stdout, ["stage", *record], lineterminator="\n"
                )
                writer.writeheader()
            writer.writerow(dict(stage=stage, **record))
    assert not by_name


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
