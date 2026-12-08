"""Synthetic file fixtures test archive contracts, not biological findings."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import stat
import tempfile
import unittest
import warnings
import zipfile

from census_cyclops.review_bundle import (
    BundleError, MANIFEST, create_bundle, main, verify_bundle,
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


class ReviewBundleTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.source = self.root / "results"
        self.fit = self.source / "fit"
        self.fit.mkdir(parents=True)
        self.metrics = b'{"fixture_only": true, "kuiper_V": 0.1}\n'
        self.binary = b"synthetic binary placeholder, not a biological fit"
        (self.fit / "phase_metrics.json").write_bytes(self.metrics)
        (self.fit / "model.npz").write_bytes(self.binary)
        (self.source / "analysis_config_frozen.json").write_text('{"schema_test_only": true}\n')
        self.completion = {"status": "fixture_only", "output_sha256": {
            "phase_metrics.json": digest(self.metrics), "model.npz": digest(self.binary)}}
        (self.fit / "fit_complete.json").write_text(json.dumps(self.completion))
        self.archive = self.root / "review.zip"

    def create(self, **kwargs):
        return create_bundle([("main", self.source)], self.archive, **kwargs)

    def rewrite(self, mutation):
        with zipfile.ZipFile(self.archive) as archive:
            entries = [(info, archive.read(info)) for info in archive.infolist()]
        entries = mutation(entries)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            with zipfile.ZipFile(self.archive, "w") as archive:
                for info, data in entries:
                    archive.writestr(info, data)

    def test_round_trip_partial_with_original_manifest_and_unchanged_sources(self):
        before = {p.relative_to(self.source): p.read_bytes() for p in self.source.rglob("*") if p.is_file()}
        report = self.create()
        self.assertEqual(report["archive_integrity"], "verified")
        self.assertEqual(report["evidence_kind"], "partial_review_evidence")
        self.assertFalse(report["complete_run_verified"])
        self.assertEqual(report["included_files"], 3)
        self.assertEqual(report["omitted_files"], 1)
        self.assertEqual(report["omission_counts"], {"extension_excluded": 1})
        self.assertEqual(report["original_completion_reference_counts"], {
            "included_bytes_match_original_completion_hash": 1,
            "omitted_original_hash_declared_not_byte_verified": 1})
        with zipfile.ZipFile(self.archive) as archive:
            self.assertEqual(archive.read("main/fit/fit_complete.json"), (self.fit / "fit_complete.json").read_bytes())
            manifest = json.loads(archive.read(MANIFEST))
            omitted = [row for row in manifest["inventory"] if not row["included"]]
            self.assertIsNone(omitted[0]["sha256"])
        self.assertEqual(before, {p.relative_to(self.source): p.read_bytes() for p in self.source.rglob("*") if p.is_file()})
        independently = verify_bundle(self.archive)
        self.assertEqual(independently, {k: v for k, v in report.items() if k != "archive"})

    def test_missing_source_output_is_distinct_from_policy_omission(self):
        (self.fit / "model.npz").unlink()
        report = self.create()
        self.assertEqual(report["omitted_files"], 0)
        self.assertEqual(report["original_completion_reference_counts"]["absent_from_selected_source_inventory"], 1)
        self.assertFalse(report["complete_run_verified"])

    def test_text_caps_inventory_all_files_and_completion_priority(self):
        (self.source / "aaa_summary.tsv").write_bytes(b"a" * 5000)
        (self.source / "oversized.txt").write_bytes(b"b" * 10001)
        report = self.create(max_file_bytes=10000, max_total_bytes=5000)
        self.assertLessEqual(report["archive_uncompressed_bytes"], 5000)
        self.assertEqual(report["omission_counts"], {
            "extension_excluded": 1, "file_size_limit": 1, "aggregate_uncompressed_size_limit": 1})
        self.assertEqual(report["omitted_completion_manifests"], [])
        with zipfile.ZipFile(self.archive) as archive:
            inventory = json.loads(archive.read(MANIFEST))["inventory"]
            self.assertEqual(len(inventory), 6)
            self.assertIn("main/fit/fit_complete.json", archive.namelist())
        with self.assertRaisesRegex(BundleError, "size cap"):
            verify_bundle(self.archive, max_total_bytes=report["archive_uncompressed_bytes"] - 1)
        with self.assertRaisesRegex(BundleError, "per-file"):
            verify_bundle(self.archive, max_file_bytes=100)

    def test_inventory_itself_cannot_exceed_cap(self):
        with self.assertRaisesRegex(BundleError, "inventory exceeds"):
            self.create(max_file_bytes=100, max_total_bytes=10000)
        self.assertFalse(self.archive.exists())

    def test_multiple_roots_same_names_do_not_collide(self):
        other = self.root / "other"
        other.mkdir()
        (other / "analysis_config_frozen.json").write_text('{"other_fixture": true}')
        report = create_bundle([("one", self.source), ("two", other)], self.archive)
        self.assertEqual(report["included_files"], 4)
        with zipfile.ZipFile(self.archive) as archive:
            self.assertNotEqual(archive.read("one/analysis_config_frozen.json"), archive.read("two/analysis_config_frozen.json"))

    def test_rejects_invalid_duplicate_labels_and_sources(self):
        other = self.root / "other"
        other.mkdir()
        for sources in [[("../unsafe", self.source)], [("same", self.source), ("same", other)],
                        [("one", self.source), ("two", self.source)]]:
            with self.subTest(sources=sources), self.assertRaises(BundleError):
                create_bundle(sources, self.archive)
        self.assertFalse(self.archive.exists())

    def test_rejects_symlink_file_directory_and_source_root(self):
        external = self.root / "external.txt"
        external.write_text("outside the selected root")
        link = self.source / "file-link.txt"
        link.symlink_to(external)
        with self.assertRaisesRegex(BundleError, "Symlink"):
            self.create()
        link.unlink()
        link = self.source / "directory-link"
        link.symlink_to(self.root, target_is_directory=True)
        with self.assertRaisesRegex(BundleError, "Symlink"):
            self.create()
        link.unlink()
        link = self.root / "root-link"
        link.symlink_to(self.source, target_is_directory=True)
        with self.assertRaisesRegex(BundleError, "Symlink"):
            create_bundle([("main", link)], self.archive)
        self.assertFalse(self.archive.exists())

    def test_nested_output_and_existing_archive_are_rejected(self):
        with self.assertRaisesRegex(BundleError, "inside a selected source"):
            create_bundle([("main", self.source)], self.source / "review.zip")
        self.archive.write_bytes(b"existing artifact")
        with self.assertRaises(FileExistsError):
            self.create()
        self.assertEqual(self.archive.read_bytes(), b"existing artifact")

    def test_archive_bytes_and_paths_are_deterministic(self):
        self.create()
        second = self.root / "second.zip"
        create_bundle([("main", self.source)], second)
        self.assertEqual(self.archive.read_bytes(), second.read_bytes())

    def test_tampered_included_file_is_rejected(self):
        self.create()
        self.rewrite(lambda entries: [(info, data + b"\n" if info.filename == "main/fit/phase_metrics.json" else data)
                                      for info, data in entries])
        with self.assertRaisesRegex(BundleError, "missing or altered"):
            verify_bundle(self.archive)

    def test_inventory_rehash_cannot_conceal_completion_hash_conflict(self):
        self.create()
        changed = b'{"fixture_only": true, "kuiper_V": 0.9}\n'
        def mutation(entries):
            result = []
            for info, data in entries:
                if info.filename == "main/fit/phase_metrics.json":
                    data = changed
                elif info.filename == MANIFEST:
                    manifest = json.loads(data)
                    row = next(row for row in manifest["inventory"] if row["path"] == "main/fit/phase_metrics.json")
                    row.update(size_bytes=len(changed), sha256=digest(changed))
                    data = json.dumps(manifest).encode()
                result.append((info, data))
            return result
        self.rewrite(mutation)
        with self.assertRaisesRegex(BundleError, "conflicts with original completion hash"):
            verify_bundle(self.archive)

    def test_conflicting_original_manifest_references_are_rejected(self):
        (self.source / "fit_complete.json").write_text(json.dumps({
            "output_sha256": {"fit/model.npz": "0" * 64}}))
        with self.assertRaisesRegex(BundleError, "Conflicting original completion hashes"):
            self.create()
        self.assertFalse(self.archive.exists())

    def test_missing_completion_hash_map_is_reported_unverified(self):
        (self.fit / "fit_complete.json").write_text("{}")
        report = self.create()
        self.assertEqual(report["completion_manifests_without_output_hashes"], ["main/fit/fit_complete.json"])
        self.assertFalse(report["complete_run_verified"])

    def test_validation_fit_graph_and_suite_completion_hashes_are_checked(self):
        # These are the three manifest names used by the new validation
        # workflows. Nested manifests can refer to the same omitted binary;
        # reference counts deliberately count declarations, not unique files.
        checkpoint = self.fit / "fit_checkpoint.json"
        (self.fit / "fit_complete.json").rename(checkpoint)
        graphs = self.source / "graphs"
        graphs.mkdir()
        graph_data = b'{"fixture_graph": true}\n'
        (graphs / "graph_specification.json").write_bytes(graph_data)
        (graphs / "graphs_complete.json").write_text(json.dumps({"output_sha256": {
            "graph_specification.json": digest(graph_data)}}))
        (self.source / "suite_complete.json").write_text(json.dumps({"output_sha256": {
            "fit/fit_checkpoint.json": digest(checkpoint.read_bytes()),
            "fit/phase_metrics.json": digest(self.metrics),
            "fit/model.npz": digest(self.binary)}}))
        report = self.create()
        self.assertEqual(report["completion_manifests_included"], 3)
        self.assertEqual(report["original_completion_reference_counts"], {
            "included_bytes_match_original_completion_hash": 4,
            "omitted_original_hash_declared_not_byte_verified": 2})
        self.assertEqual(report["omitted_completion_manifests"], [])

        changed = b'{"fixture_only": true, "kuiper_V": 0.9}\n'
        def mutation(entries):
            result = []
            for info, data in entries:
                if info.filename == "main/fit/phase_metrics.json":
                    data = changed
                elif info.filename == MANIFEST:
                    manifest = json.loads(data)
                    row = next(row for row in manifest["inventory"] if row["path"] == "main/fit/phase_metrics.json")
                    row.update(size_bytes=len(changed), sha256=digest(changed))
                    data = json.dumps(manifest).encode()
                result.append((info, data))
            return result
        self.rewrite(mutation)
        with self.assertRaisesRegex(BundleError, "conflicts with original completion hash"):
            verify_bundle(self.archive)

    def test_unsafe_and_uninventoried_zip_members_are_rejected(self):
        self.create()
        original = self.archive.read_bytes()
        for name, mode in [("../escape.txt", stat.S_IFREG), ("/absolute.txt", stat.S_IFREG),
                           ("main/link", stat.S_IFLNK), ("main/uninventoried.txt", stat.S_IFREG),
                           ("main/fit/phase_metrics.json", stat.S_IFREG)]:
            with self.subTest(name=name, mode=mode):
                self.archive.write_bytes(original)
                info = zipfile.ZipInfo(name)
                info.create_system = 3
                info.external_attr = (mode | 0o644) << 16
                self.rewrite(lambda entries: entries + [(info, b"unexpected")])
                with self.assertRaises(BundleError):
                    verify_bundle(self.archive)

    def test_unsafe_original_completion_paths_are_rejected(self):
        for relative in ["../outside.txt", "/outside.txt", "dir\\outside.txt"]:
            with self.subTest(relative=relative):
                (self.fit / "fit_complete.json").write_text(json.dumps({"output_sha256": {relative: "0" * 64}}))
                with self.assertRaisesRegex(BundleError, "Unsafe archive path"):
                    self.create()
        self.assertFalse(self.archive.exists())

    def test_cli_create_and_verify_report_partial_evidence(self):
        output = io.StringIO()
        with redirect_stdout(output):
            main(["create", "--source", f"main={self.source}", "--out", str(self.archive)])
        self.assertFalse(json.loads(output.getvalue())["complete_run_verified"])
        output = io.StringIO()
        with redirect_stdout(output):
            main(["verify", str(self.archive)])
        self.assertEqual(json.loads(output.getvalue())["archive_integrity"], "verified")


if __name__ == "__main__":
    unittest.main()
