"""Local notebook setup checks; these do not exercise live Colab or DriveFS."""
import ast
import hashlib
import json
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import warnings
import zipfile


NOTEBOOK = Path(__file__).resolve().parents[1] / "Circadian_Validation_Colab.ipynb"


class ColabNotebookTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.notebook = json.loads(NOTEBOOK.read_text())
        helper = next("".join(cell["source"]) for cell in cls.notebook["cells"]
                      if cell["cell_type"] == "code" and "def safe_extract_input(" in "".join(cell["source"]))
        cls.api = dict(Path=Path, hashlib=hashlib, json=json, shutil=shutil,
                       tempfile=tempfile, subprocess=subprocess)
        exec(compile(helper, str(NOTEBOOK) + ":helpers", "exec"), cls.api)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        frozen = self.api["FROZEN_REL"]
        self.required = [self.api["CONFIG_REL"]] + [frozen + "/" + name
            for name in ("freeze.json", "export.json", "counts.npz", "obs.tsv.gz")]

    def archive(self, extra=()):
        path = self.root / "input.zip"
        with zipfile.ZipFile(path, "w") as archive:
            for name in self.required:
                archive.writestr(name, b"synthetic setup fixture only\n")
            for name, value in extra:
                archive.writestr(name, value)
        return path

    def test_all_code_cells_parse_and_have_no_saved_outputs(self):
        for index, cell in enumerate(self.notebook["cells"]):
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]), filename=f"cell_{index}")
                self.assertFalse(cell.get("outputs"))
                self.assertIsNone(cell.get("execution_count"))

    def test_valid_extraction_checks_bytes_and_preserves_existing_destination(self):
        archive = self.archive()
        destination = self.root / "input"
        self.api["safe_extract_input"](archive, destination)
        for name in self.required:
            self.assertEqual((destination / name).read_bytes(), b"synthetic setup fixture only\n")
        record = json.loads((destination / "input_transfer.json").read_text())
        self.assertEqual(record["archive_sha256"], hashlib.sha256(archive.read_bytes()).hexdigest())
        with self.assertRaises(FileExistsError):
            self.api["safe_extract_input"](archive, destination)
        self.assertTrue((destination / self.required[0]).is_file())

    def test_unsafe_and_unexpected_members_rejected_before_extraction(self):
        for name in ("../escape", "/absolute", "data\\escape", "README.md", "C:/drive"):
            with self.subTest(name=name):
                archive = self.archive([(name, b"bad")])
                with self.assertRaises(ValueError):
                    self.api["safe_extract_input"](archive, self.root / "input")
                self.assertFalse((self.root / "input").exists())

    def test_symlink_member_is_not_followed(self):
        member = zipfile.ZipInfo(self.api["FROZEN_REL"] + "/link")
        member.create_system = 3
        member.external_attr = (stat.S_IFLNK | 0o777) << 16
        archive = self.archive([(member, "../../escape")])
        with self.assertRaises(ValueError):
            self.api["safe_extract_input"](archive, self.root / "input")
        self.assertFalse((self.root / "input").exists())

    def test_duplicate_member_rejected(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            archive = self.archive([(self.required[0], b"different")])
        with self.assertRaises(ValueError):
            self.api["safe_extract_input"](archive, self.root / "input")

    def test_uncompressed_size_limit_enforced(self):
        archive = self.archive()
        with self.assertRaisesRegex(ValueError, "size cap"):
            self.api["safe_extract_input"](archive, self.root / "input", max_uncompressed_bytes=1)
        self.assertFalse((self.root / "input").exists())

    def test_missing_full_input_removes_only_new_staging_directory(self):
        path = self.root / "partial.zip"
        sentinel = self.root / "existing_result"
        sentinel.write_text("keep")
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr(self.api["CONFIG_REL"], b"{}")
        with self.assertRaisesRegex(ValueError, "missing required"):
            self.api["safe_extract_input"](path, self.root / "input")
        self.assertEqual(sentinel.read_text(), "keep")
        self.assertFalse(list(self.root.glob("buffa_input_staging_*")))

    def test_actual_process_lock_release_and_rename_on_local_filesystem(self):
        result = self.api["probe_checkpoint_filesystem"](self.root, sys.executable)
        self.assertEqual(result["exclusive_process_lock"], "passed")
        self.assertEqual(result["lock_release"], "passed")
        self.assertEqual(result["directory_rename_and_hash"], "passed")
        self.assertFalse(list(self.root.iterdir()))

    def test_unsupported_locking_stops_and_cleans_up_probe(self):
        with patch("fcntl.flock", side_effect=OSError("not supported")):
            with self.assertRaisesRegex(RuntimeError, "No fits were started"):
                self.api["probe_checkpoint_filesystem"](self.root, sys.executable)
        self.assertFalse(list(self.root.iterdir()))


if __name__ == "__main__":
    unittest.main()
