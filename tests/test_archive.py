"""Check the integrity of the files in the analysis archive."""

from hashlib import file_digest
import json
from pathlib import Path
import unittest


class ArchiveTest(unittest.TestCase):
    def test_archived_file_checksums(self):
        analysis = Path(__file__).resolve().parents[1] / "analysis"
        manifest = json.loads((analysis / "checksums.json").read_text(encoding="utf-8"))
        self.assertTrue(manifest)
        for rel_path, expected in manifest.items():
            with self.subTest(path=rel_path):
                with (analysis / rel_path).open("rb") as source:
                    self.assertEqual(file_digest(source, "sha256").hexdigest(), expected)
