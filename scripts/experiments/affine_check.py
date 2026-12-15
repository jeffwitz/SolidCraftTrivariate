from affine_space import evaluate_field
from pathlib import Path
import json, sys
from native_analysis.traction_jump import measure


def check(folder, name):
    def read(key):
        return json.loads((folder / (key + ".json")).read_bytes())

    sol = read(name)

    def field(p, c, x, mat, **kwargs):
        return evaluate_field(c, x, mat, stresses=True, trace=True)

    report = measure(
        read("feature")["body"], sol, read("job")["material"], order=5, evaluator=field
    )
    rows = report.pop("faces")
    joined = {frozenset((tuple(x[:3]), tuple(x[3:]))) for x in sol["joins"]}
    active = [r for r in rows if frozenset((r["first"], r["second"])) in joined]
    report.update(
        count=len(rows),
        worst_vm_face=max(rows, key=lambda r: r["vm_jump_mpa"]),
        max_jump=max(r["vm_jump_mpa"] for r in rows),
        max_tensor=max(r["tensor_jump_mpa"] for r in rows),
        max_jet=max((r["tensor_jump_mpa"] for r in active), default=None),
        active=len(active),
    )
    print(name, report, flush=True)
    (folder / (name + "-interfaces.json")).write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )


if __name__ == "__main__":
    for name in sys.argv[2:]:
        check(Path(sys.argv[1]), name)
