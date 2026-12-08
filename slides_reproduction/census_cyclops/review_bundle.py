"""Bounded, explicitly partial review archives; no raw-data execution or extraction.

Example::

    python -m census_cyclops.review_bundle create \
        --source main=reproduction_results/census_run \
        --source checks=reproduction_results/robustness_run --out review.zip
    python -m census_cyclops.review_bundle verify review.zip

The ZIP contains selected text files and an inventory of every included/omitted
source file. Original completion manifests are copied without modification.
Archive integrity is distinct from complete-run verification or biological
validation; this tool never declares either of the latter.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import tempfile
import zipfile


MANIFEST = "REVIEW_BUNDLE.json"
SCHEMA_VERSION = 1
DEFAULT_MAX_FILE_BYTES = 2 * 1024 * 1024
DEFAULT_MAX_TOTAL_BYTES = 25 * 1024 * 1024
TEXT_SUFFIXES = frozenset({".json", ".tsv", ".csv", ".txt", ".md",
                           ".yaml", ".yml", ".toml", ".ini", ".cfg"})
OMISSION_REASONS = frozenset({"extension_excluded", "file_size_limit",
                              "aggregate_uncompressed_size_limit", "non_regular_file"})
LIMITATIONS = [
    "Partial review evidence: omitted source files have not been byte-verified.",
    "Included completion manifests retain their original declared output hashes.",
    "Archive hashes establish internal byte integrity, not authenticated provenance.",
    "This archive does not establish complete execution, reproduction, or biological validation.",
]


class BundleError(ValueError):
    """Unsafe, inconsistent, or over-limit review archive."""


def _json_bytes(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise BundleError(f"Duplicate JSON key: {key!r}")
        result[key] = value
    return result


def _load_json(data, name):
    try:
        return json.loads(data.decode("utf-8"), object_pairs_hook=_json_object,
                          parse_constant=lambda value: (_ for _ in ()).throw(
                              BundleError(f"Nonfinite JSON constant in {name}: {value}")))
    except (UnicodeError, json.JSONDecodeError) as error:
        raise BundleError(f"Invalid UTF-8 JSON in {name}: {error}") from error


def _safe_path(name):
    if not isinstance(name, str) or not name or "\\" in name or "\x00" in name:
        raise BundleError(f"Unsafe archive path: {name!r}")
    path = PurePosixPath(name)
    if (path.is_absolute() or any(part in {"", ".", ".."} for part in name.split("/"))
            or any(":" in part for part in path.parts) or str(path) != name):
        raise BundleError(f"Unsafe archive path: {name!r}")
    return path


def _valid_label(label):
    return isinstance(label, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", label) is not None


def _reject_symlink_components(path):
    path = Path(os.path.abspath(path))
    for component in [*reversed(path.parents), path]:
        if component.is_symlink():
            raise BundleError(f"Symlink paths are not allowed: {component}")
    return path


def _limits(max_file_bytes, max_total_bytes):
    if (type(max_file_bytes) is not int or type(max_total_bytes) is not int
            or max_file_bytes <= 0 or max_total_bytes <= 0):
        raise BundleError("Size limits must be positive integer byte counts.")


def _is_completion_manifest(name):
    base = PurePosixPath(name).name
    # The validation checkpoint store uses fit_checkpoint.json; the original
    # pipeline, graph cache, and suite wrapper use *_complete.json. Run/code
    # identity records are not output-hash manifests and are not interpreted.
    return base == "fit_checkpoint.json" or base.endswith("_complete.json")


def _priority(name):
    base = PurePosixPath(name).name.lower()
    if _is_completion_manifest(name):
        return 0, name
    if any(word in base for word in ("manifest", "status", "config", "specification", "provenance", "freeze", "export")):
        return 1, name
    return 2, name


@dataclass
class _Candidate:
    root: Path
    relative: str
    identity: tuple
    record: dict


def _identity(info):
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def _walk_error(error):
    raise BundleError(f"Cannot inventory a selected source directory: {error}") from error


def _scan_sources(sources, out):
    if not sources:
        raise BundleError("At least one explicitly named --source LABEL=DIR is required.")
    labels, roots, candidates, source_records = set(), set(), [], []
    for label, directory in sources:
        if not _valid_label(label) or label in labels:
            raise BundleError(f"Source labels must be unique safe names: {label!r}")
        labels.add(label)
        root = _reject_symlink_components(directory)
        if not root.is_dir():
            raise BundleError(f"Source is not a directory: {root}")
        root = root.resolve()
        if root in roots:
            raise BundleError(f"The same source directory was selected twice: {root}")
        roots.add(root)
        if out.is_relative_to(root):
            raise BundleError("The output archive cannot be inside a selected source directory.")
        source_records.append({"label": label, "directory_name": root.name})
        for current, directories, filenames in os.walk(root, followlinks=False, onerror=_walk_error):
            directories.sort()
            for name in directories:
                if (Path(current) / name).is_symlink():
                    raise BundleError(f"Symlink directories are not allowed: {Path(current) / name}")
            for name in sorted(filenames):
                path = Path(current) / name
                info = path.lstat()
                if stat.S_ISLNK(info.st_mode):
                    raise BundleError(f"Symlink files are not allowed: {path}")
                relative = path.relative_to(root).as_posix()
                member = f"{label}/{relative}"
                _safe_path(member)
                record = {"path": member, "source_label": label, "source_relative_path": relative,
                          "size_bytes": info.st_size, "included": False, "sha256": None,
                          "reason": "aggregate_uncompressed_size_limit"}
                if not stat.S_ISREG(info.st_mode):
                    record["reason"] = "non_regular_file"
                elif path.suffix.lower() not in TEXT_SUFFIXES:
                    record["reason"] = "extension_excluded"
                candidates.append(_Candidate(root, relative, _identity(info), record))
    return sorted(source_records, key=lambda row: row["label"]), sorted(candidates, key=lambda x: x.record["path"])


def _read_source(candidate, max_file_bytes):
    """Open each path component without following symlinks, then bound the read."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    directory_flags = flags | getattr(os, "O_DIRECTORY", 0)
    directory_fd = os.open(candidate.root, directory_flags)
    descriptor = None
    try:
        parts = PurePosixPath(candidate.relative).parts
        for part in parts[:-1]:
            next_fd = os.open(part, directory_flags, dir_fd=directory_fd)
            os.close(directory_fd)
            directory_fd = next_fd
        descriptor = os.open(parts[-1], flags, dir_fd=directory_fd)
        before = os.fstat(descriptor)
        if not stat.S_ISREG(before.st_mode) or _identity(before) != candidate.identity:
            raise BundleError(f"Source file changed during inventory: {candidate.record['path']}")
        with os.fdopen(descriptor, "rb", closefd=False) as handle:
            data = handle.read(max_file_bytes + 1)
        if len(data) > max_file_bytes or len(data) != before.st_size or _identity(os.fstat(descriptor)) != _identity(before):
            raise BundleError(f"Source file changed or exceeded its limit: {candidate.record['path']}")
        return data
    finally:
        if descriptor is not None:
            os.close(descriptor)
        os.close(directory_fd)


def _zip_info(name):
    info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_DEFLATED
    info.create_system = 3
    info.external_attr = (stat.S_IFREG | 0o644) << 16
    return info


def create_bundle(sources, out, *, max_file_bytes=DEFAULT_MAX_FILE_BYTES,
                  max_total_bytes=DEFAULT_MAX_TOTAL_BYTES):
    """Create a new bounded archive and return its independent verification report.

    ``sources`` is a sequence of ``(label, directory)`` pairs. File selection
    reserves a conservative amount for the complete inventory; completion
    manifests, configuration, and status records are selected before summaries.
    Existing archives are never overwritten. Sources are only read.
    """
    _limits(max_file_bytes, max_total_bytes)
    out = _reject_symlink_components(out)
    if out.exists():
        raise FileExistsError(f"Archive already exists: {out}")
    source_records, candidates = _scan_sources(list(sources), out)
    for candidate in candidates:
        if candidate.record["reason"] == "aggregate_uncompressed_size_limit" and candidate.record["size_bytes"] > max_file_bytes:
            candidate.record["reason"] = "file_size_limit"
    manifest = {"schema_version": SCHEMA_VERSION, "evidence_kind": "partial_review_evidence",
                "complete_run_verified": False, "sources": source_records,
                "policy": {"text_suffixes": sorted(TEXT_SUFFIXES), "max_file_bytes": max_file_bytes,
                           "max_total_uncompressed_bytes": max_total_bytes,
                           "limits_include_inventory": True, "manifest_selection_priority": True,
                           "omitted_file_bytes_hashed": False},
                "limitations": LIMITATIONS, "inventory": [item.record for item in candidates]}
    # Fixed-width placeholder hashes reserve at least the eventual JSON size.
    reserved = {**manifest, "inventory": [{**item.record, "sha256": "0" * 64,
        "reason": "aggregate_uncompressed_size_limit"} for item in candidates]}
    reserve_bytes = len(_json_bytes(reserved))
    if reserve_bytes > min(max_file_bytes, max_total_bytes):
        raise BundleError("The complete inventory exceeds the configured size cap; narrow the sources or explicitly raise the caps.")
    remaining = max_total_bytes - reserve_bytes
    out.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(prefix="review-bundle-", suffix=".zip.tmp", dir=out.parent)
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for candidate in sorted(candidates, key=lambda item: _priority(item.record["path"])):
                record = candidate.record
                if record["reason"] != "aggregate_uncompressed_size_limit" or record["size_bytes"] > remaining:
                    continue
                data = _read_source(candidate, max_file_bytes)
                record.update(included=True, reason="included", sha256=hashlib.sha256(data).hexdigest())
                remaining -= len(data)
                archive.writestr(_zip_info(record["path"]), data)
            metadata = _json_bytes(manifest)
            if len(metadata) > reserve_bytes:
                raise BundleError("Inventory reservation failed; archive was not published.")
            archive.writestr(_zip_info(MANIFEST), metadata)
        report = verify_bundle(temporary, max_file_bytes=max_file_bytes, max_total_bytes=max_total_bytes)
        # Linking a complete temporary file is atomic and fails if out appeared
        # concurrently. Unlike rename/replace, it cannot overwrite that file.
        os.link(temporary, out)
        return {**report, "archive": str(out)}
    finally:
        temporary.unlink(missing_ok=True)


def _completion_coverage(payloads, inventory):
    declared, references, unchecked = {}, [], []
    manifest_count = 0
    for name, data in sorted(payloads.items()):
        if not name.lower().endswith(".json"):
            continue
        # Completion manifests have a contract; unrelated JSON is preserved
        # verbatim without being interpreted as a completion record.
        if not _is_completion_manifest(name):
            continue
        record = _load_json(data, name)
        manifest_count += 1
        hashes = record.get("output_sha256") if isinstance(record, dict) else None
        if not isinstance(hashes, dict) or not hashes:
            unchecked.append(name)
            continue
        for relative, expected in sorted(hashes.items()):
            _safe_path(relative)
            if not isinstance(expected, str) or re.fullmatch(r"[0-9a-fA-F]{64}", expected) is None:
                raise BundleError(f"Invalid original completion hash in {name}: {relative}")
            member = str(PurePosixPath(name).parent / relative)
            expected = expected.lower()
            if member in declared and declared[member] != expected:
                raise BundleError(f"Conflicting original completion hashes for {member}")
            declared[member] = expected
            item = inventory.get(member)
            if member in payloads:
                actual = hashlib.sha256(payloads[member]).hexdigest()
                if actual != expected:
                    raise BundleError(f"Included output conflicts with original completion hash: {member} (manifest {name})")
                status = "included_bytes_match_original_completion_hash"
            elif item is not None:
                status = "omitted_original_hash_declared_not_byte_verified"
            else:
                status = "absent_from_selected_source_inventory"
            references.append({"completion_manifest": name, "output_path": member,
                               "declared_sha256": expected, "status": status})
    return {"completion_manifests_included": manifest_count,
            "completion_manifests_without_output_hashes": unchecked,
            "original_completion_references": references,
            "original_completion_reference_counts": dict(sorted(Counter(row["status"] for row in references).items()))}


def verify_bundle(path, *, max_file_bytes=DEFAULT_MAX_FILE_BYTES,
                  max_total_bytes=DEFAULT_MAX_TOTAL_BYTES):
    """Verify bounded ZIP bytes and original manifest coverage without extracting.

    Explicit caller caps govern reads; caps declared inside the untrusted
    archive never enlarge them. This verifies consistency, not authenticity.
    """
    _limits(max_file_bytes, max_total_bytes)
    payloads, names, total = {}, set(), 0
    with zipfile.ZipFile(path, "r") as archive:
        for info in archive.infolist():
            _safe_path(info.filename)
            if info.filename in names:
                raise BundleError(f"Duplicate ZIP member: {info.filename}")
            names.add(info.filename)
            kind = stat.S_IFMT(info.external_attr >> 16)
            if info.is_dir() or kind not in {0, stat.S_IFREG}:
                raise BundleError(f"Symlink/directory/special ZIP members are not allowed: {info.filename}")
            if info.flag_bits & 1:
                raise BundleError("Encrypted ZIP members are not supported.")
            if info.file_size > max_file_bytes:
                raise BundleError(f"ZIP member exceeds per-file size cap: {info.filename}")
            total += info.file_size
            if total > max_total_bytes:
                raise BundleError("Archive exceeds aggregate uncompressed size cap.")
        if MANIFEST not in names:
            raise BundleError(f"Archive lacks {MANIFEST}.")
        for info in archive.infolist():
            with archive.open(info, "r") as handle:
                data = handle.read(max_file_bytes + 1)
                if len(data) != info.file_size or len(data) > max_file_bytes or handle.read(1):
                    raise BundleError(f"ZIP member size disagrees with its bounded content: {info.filename}")
            payloads[info.filename] = data
    manifest = _load_json(payloads.pop(MANIFEST), MANIFEST)
    if (not isinstance(manifest, dict) or manifest.get("schema_version") != SCHEMA_VERSION
            or manifest.get("evidence_kind") != "partial_review_evidence"
            or manifest.get("complete_run_verified") is not False):
        raise BundleError("Unsupported or misleading review-bundle manifest.")
    sources = manifest.get("sources")
    if not isinstance(sources, list) or not sources:
        raise BundleError("Manifest sources are missing.")
    labels = [row.get("label") if isinstance(row, dict) else None for row in sources]
    if any(not _valid_label(label) for label in labels) or len(set(labels)) != len(labels):
        raise BundleError("Invalid/duplicate source labels in manifest.")
    rows = manifest.get("inventory")
    if not isinstance(rows, list):
        raise BundleError("Manifest inventory must be a list.")
    inventory, expected_members = {}, set()
    for item in rows:
        if not isinstance(item, dict):
            raise BundleError("Invalid inventory row.")
        name = item.get("path")
        _safe_path(name)
        relative, label = item.get("source_relative_path"), item.get("source_label")
        _safe_path(relative)
        if label not in labels or name != f"{label}/{relative}" or name in inventory:
            raise BundleError(f"Duplicate/inconsistent inventory path: {name!r}")
        if type(item.get("size_bytes")) is not int or item["size_bytes"] < 0:
            raise BundleError(f"Invalid inventory size: {name}")
        if type(item.get("included")) is not bool:
            raise BundleError(f"Missing inclusion status: {name}")
        inventory[name] = item
        if item["included"]:
            expected_members.add(name)
            digest = item.get("sha256")
            if item.get("reason") != "included" or not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None:
                raise BundleError(f"Invalid included-file checksum/status: {name}")
            data = payloads.get(name)
            if data is None or len(data) != item["size_bytes"] or hashlib.sha256(data).hexdigest() != digest:
                raise BundleError(f"Included member is missing or altered: {name}")
        elif item.get("reason") not in OMISSION_REASONS or item.get("sha256") is not None:
            raise BundleError(f"Omitted file must be explicitly unverified: {name}")
    if set(payloads) != expected_members:
        raise BundleError("ZIP members do not exactly match the included-file inventory.")
    omitted = [row for row in rows if not row["included"]]
    omitted_manifests = [row["path"] for row in omitted if _priority(row["path"])[0] == 0]
    coverage = _completion_coverage(payloads, inventory)
    return {"schema_version": SCHEMA_VERSION, "evidence_kind": "partial_review_evidence",
            "archive_integrity": "verified", "complete_run_verified": False,
            "included_files": len(payloads), "omitted_files": len(omitted),
            "archive_uncompressed_bytes": total,
            "omission_counts": dict(sorted(Counter(row["reason"] for row in omitted).items())),
            "omitted_completion_manifests": omitted_manifests,
            **coverage, "limitations": LIMITATIONS}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="command", required=True)
    create = subparsers.add_parser("create", help="Create a partial text review archive from explicit directories.")
    create.add_argument("--source", action="append", required=True, metavar="LABEL=DIR")
    create.add_argument("--out", required=True, type=Path)
    verify = subparsers.add_parser("verify", help="Verify archive bytes and completion-hash coverage without extraction.")
    verify.add_argument("archive", type=Path)
    for command in (create, verify):
        command.add_argument("--max-file-bytes", type=int, default=DEFAULT_MAX_FILE_BYTES)
        command.add_argument("--max-total-bytes", type=int, default=DEFAULT_MAX_TOTAL_BYTES)
    args = parser.parse_args(argv)
    try:
        limits = {"max_file_bytes": args.max_file_bytes, "max_total_bytes": args.max_total_bytes}
        if args.command == "create":
            if any("=" not in source for source in args.source):
                raise BundleError("Each --source must be LABEL=DIR.")
            report = create_bundle([tuple(source.split("=", 1)) for source in args.source], args.out, **limits)
        else:
            report = verify_bundle(args.archive, **limits)
        print(_json_bytes(report).decode("utf-8"), end="")
    except (OSError, BundleError, zipfile.BadZipFile) as error:
        parser.exit(2, f"review_bundle: {error}\n")


if __name__ == "__main__":
    main()
