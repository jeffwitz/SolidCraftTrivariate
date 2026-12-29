"""Distribution notices must cover the locked source even for optional targets."""

import tempfile
import unittest
from pathlib import Path

from scripts.rust_notices import notices


class RegistryNotices(unittest.TestCase):
    def test_compression_crates_and_alternative_terms(self):
        for expression, path in (
            ("0BSD OR MIT OR Apache-2.0", "LICENSE-MIT"),
            ("MIT OR Zlib OR Apache-2.0", "LICENSE-MIT.md"),
            ("MIT", "LICENSE.md"),
        ):
            with self.subTest(expression=expression), tempfile.TemporaryDirectory() as work:
                root = Path(work)
                package = dict(name="library", manifest_path=root / "Cargo.toml", license=expression)
                (root / path).write_text("Required attribution  \n")
                if expression != "MIT":
                    (root / "LICENSE").write_text("Different terms")
                self.assertEqual(list(notices(package)), ["Required attribution"])

    def test_an_ambiguous_file_cannot_replace_the_chosen_license(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            (root / "LICENSE").write_text("Different terms")
            package = dict(name="library", manifest_path=root / "Cargo.toml", license="MIT OR Zlib OR Apache-2.0")
            with self.assertRaisesRegex(ValueError, "Missing MIT notice"):
                list(notices(package))
            package["license"] = "MIT AND extra terms"
            with self.assertRaisesRegex(ValueError, "Review library license"):
                list(notices(package))
            (root / "LICENSE-MIT").write_text("First")
            (root / "LICENSE-UNICODE").write_text("Also required")
            package["license"] = "(MIT OR Apache-2.0) AND Unicode-3.0"
            self.assertEqual(list(notices(package)), ["First", "Also required"])
