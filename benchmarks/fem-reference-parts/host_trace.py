"""Audit one-sided FieldCraft inverses in a second private build only."""

from pathlib import Path
import shutil
import subprocess

from ledger import sha
from records import dump

TRACE = "fieldcraft_trace"


def instrument(host):
    """Add logging at the real inverse. The scope covers only explicit probes."""
    folder = host / "crates/iga-step/src"
    lib = folder / "lib.rs"
    module = folder / "rounded.rs"
    before = {p: p.read_bytes() for p in (lib, module)}
    prefix = "points: problem.at.iter().map(|x| native.at(*x)).collect(),"
    inverse = "let (id, uvw) = self.geometry.locate(x, reach)?;"
    call = """points: problem.at.iter().map(|x| {
            EXPLICIT_PROBE.with(|flag| flag.set(true));
            let reading = native.at(*x);
            EXPLICIT_PROBE.with(|flag| flag.set(false));
            reading
        }).collect(),"""
    local = """
std::thread_local! {
    static EXPLICIT_PROBE: std::cell::Cell<bool> = const {std::cell::Cell::new(false)};
}
"""
    observe = r"""
        if super::EXPLICIT_PROBE.with(|flag| flag.get()) {
            eprintln!("FEMPROBE [{:?},{:?},{},{:?}]", x, reach, id, uvw);
        }"""
    if lib.read_text().count(prefix) != 1 or module.read_text().count(inverse) != 1:
        raise ValueError("the pinned native probe path changed")
    lib.write_text(lib.read_text().replace(prefix, call) + local)
    module.write_text(module.read_text().replace(inverse, inverse + observe))
    return before


def build_trace(host, args, env, out):
    original = instrument(host)
    try:
        # Keep the original binary. Only relink this diagnostic driver.
        subprocess.run(
            [*args, "--example", "fieldcraft_case"], cwd=host, env=env, check=True
        )
        target = Path(env["CARGO_TARGET_DIR"])
        shutil.copy2(target / "release/examples/fieldcraft_case", out / TRACE)
        dump(
            out / "trace.json",
            dict(
                executable=sha(out / TRACE),
                reference=sha(out / "fieldcraft_case"),
                observed={p.name: sha(p) for p in original},
            ),
        )
    finally:
        for path, data in original.items():
            path.write_bytes(data)
