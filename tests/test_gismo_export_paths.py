"""Filesystem regression for export-gismo. Pass the built CLI as argv[1]."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    cli = Path(sys.argv[1]).resolve(strict=True)
    fixture = Path(__file__).parent / "references/gismo/asymmetric_native_body.json"
    with tempfile.TemporaryDirectory() as temp:
        base = Path(temp)
        source = base / "source.json"
        source.write_bytes(fixture.read_bytes())
        (base / "sub").mkdir()
        (base / "alias").symlink_to(base / "sub", target_is_directory=True)
        os.link(source, base / "hardlink")
        def refused(outputs):
            r = subprocess.run([cli, "export-gismo", source, "native-parents", *outputs],
                               cwd=base, capture_output=True, text=True)
            assert r.returncode and "must be distinct" in (r.stdout+r.stderr), r
            assert source.read_bytes() == fixture.read_bytes()
            assert not (base / "new.xml").exists()
        refused(["new.xml", "sub/../source.json", "bounds.json", "audit.json"])
        refused(["new.xml", "hardlink", "bounds.json", "audit.json"])
        refused(["new.xml", "alias/missing/out", "sub/missing/out", "audit.json"])


if __name__ == "__main__":
    main()
