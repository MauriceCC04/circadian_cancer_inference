"""Atomic, content-verified checkpoints for expensive validation fits.

These checkpoints are deliberately separate from the historical reproduction
fits. A saved model without this module's manifest is never silently adopted.
Completed fits are reused only under the same run and fit identities. Failed
attempts are retained under ``_incomplete`` for inspection, then retried in a
new attempt directory. This is fit-level recovery, not optimizer-state recovery.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path, PurePosixPath
import platform
from uuid import uuid4

import numpy as np
import pandas as pd

from .pipeline import configuration_hash, json_ready, write_json


SCHEMA_VERSION = 1


class CheckpointError(RuntimeError):
    """An existing artifact cannot safely be reused or overwritten."""


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def array_digest(value):
    """Hash shape, exact dtype and canonical row-major array contents."""
    array = np.asarray(value)
    if array.dtype.hasobject:
        raise TypeError("Object arrays require explicit conversion before hashing")
    digest = hashlib.sha256()
    digest.update(json.dumps([array.shape, array.dtype.str]).encode())
    # nditer limits copies for non-contiguous feature slices at atlas scale.
    with np.nditer(array, flags=["external_loop", "buffered", "zerosize_ok"],
                   op_flags=["readonly"], order="C", buffersize=131072) as chunks:
        for chunk in chunks:
            digest.update(chunk.tobytes(order="C"))
    return digest.hexdigest()


def frame_digest(frame):
    """Content/order signature for observation metadata; pandas version is pinned.

    Hash serialized chunks rather than a large whole-frame string. Include null
    masks separately so missing metadata cannot alias literal empty strings.
    """
    digest = hashlib.sha256()
    digest.update(json.dumps([[str(c), str(d)] for c, d in zip(frame.columns, frame.dtypes)]).encode())
    digest.update(str(frame.shape).encode())
    for start in range(0, len(frame), 8192):
        block = frame.iloc[start:start + 8192]
        digest.update(block.to_csv(index=False, header=False, float_format="%.17g").encode())
        digest.update(block.isna().to_numpy(dtype=np.uint8).tobytes())
    return digest.hexdigest()


def runtime_identity():
    versions = {}
    for name in ["numpy", "pandas", "scipy", "scikit-learn", "threadpoolctl"]:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    return {"python": platform.python_version(), "platform": platform.platform(),
            "machine": platform.machine(), "packages": versions}


def atomic_table(rows, path):
    """Replace a diagnostic table only after a complete TSV has been written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    frame = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    frame.to_csv(temporary, sep="\t", index=False)
    temporary.replace(path)


def _read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError) as error:
        raise CheckpointError(f"Unreadable checkpoint metadata: {path}: {error}") from error


def _safe_file(directory, name):
    relative = PurePosixPath(name)
    if relative.is_absolute() or not relative.parts or any(p in {"..", "."} for p in relative.parts):
        raise CheckpointError(f"Unsafe checkpoint output path: {name!r}")
    path = directory.joinpath(*relative.parts)
    cursor = directory
    if cursor.is_symlink():
        raise CheckpointError(f"Symlink checkpoint directory forbidden: {directory}")
    for part in relative.parts:
        cursor = cursor / part
        if cursor.is_symlink():
            raise CheckpointError(f"Symlink checkpoint output forbidden: {cursor}")
    if not path.is_file():
        raise CheckpointError(f"Checkpoint output missing/altered: {path}")
    return path


def _output_hashes(directory):
    result = {}
    for path in sorted(directory.rglob("*")):
        if path.is_symlink():
            raise CheckpointError(f"Symlink checkpoint output forbidden: {path}")
        if path.is_file() and path.name != "fit_checkpoint.json":
            result[path.relative_to(directory).as_posix()] = file_digest(path)
    return result


class CheckpointStore:
    """One immutable run identity plus independently committed fit directories.

    Call with a complete run identity (config, input content/provenance, code and
    runtime) and use as a context manager. ``fit`` takes a per-job identity plus
    callbacks to compute and save a standard :class:`model.FitResult`.
    """

    def __init__(self, root, run_identity, *, resume=False):
        self.root = Path(root).resolve()
        self.identity = json_ready(run_identity)
        self.identity_sha256 = configuration_hash(self.identity)
        self.resume = resume
        self.executed = 0
        self.resumed = 0
        self._lock = None

    def __enter__(self):
        # flock releases automatically after a killed process; unlike a stale
        # sentinel file it does not require an unsafe lock-deletion option.
        import fcntl
        self.root.mkdir(parents=True, exist_ok=True)
        lock_path = self.root / ".checkpoint.lock"
        if lock_path.is_symlink():
            raise CheckpointError("Checkpoint lock must not be a symlink")
        self._lock = lock_path.open("a+")
        try:
            fcntl.flock(self._lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            specification = self.root / "checkpoint_run.json"
            existing = [p for p in self.root.iterdir() if p.name != ".checkpoint.lock"]
            if existing:
                if not self.resume:
                    raise CheckpointError("Output directory is not empty; use --resume for verified checkpoints or choose a new directory.")
                if not specification.is_file() or specification.is_symlink():
                    raise CheckpointError("Legacy/unverified output directory has no checkpoint_run.json; preserve it and choose a new output directory.")
                prior = _read_json(specification)
                if (prior.get("schema_version") != SCHEMA_VERSION
                        or prior.get("run_identity_sha256") != self.identity_sha256
                        or prior.get("run_identity") != self.identity):
                    raise CheckpointError("Incompatible checkpoint run identity: code, configuration, runtime or frozen inputs changed; choose a new directory.")
            else:
                write_json(specification, {"schema_version": SCHEMA_VERSION,
                    "run_identity": self.identity, "run_identity_sha256": self.identity_sha256,
                    "created_utc": utc_now()})
            return self
        except BaseException:
            self.__exit__(None, None, None)
            raise

    def __exit__(self, *unused):
        if self._lock is not None:
            self._lock.close()
            self._lock = None

    def _job_path(self, directory):
        path = Path(directory).absolute()
        try:
            relative = path.relative_to(self.root)
        except ValueError as error:
            raise CheckpointError("Fit directory must be inside the checkpoint root") from error
        if not relative.parts or any(part in {".", ".."} for part in relative.parts):
            raise CheckpointError("Invalid fit directory")
        current = self.root
        for part in relative.parts:
            current = current / part
            if current.is_symlink():
                raise CheckpointError(f"Symlink checkpoint directory forbidden: {current}")
        return path, relative.as_posix()

    def _verify(self, directory, identity):
        manifest_path = directory / "fit_checkpoint.json"
        if not manifest_path.is_file() or manifest_path.is_symlink():
            raise CheckpointError(f"Existing fit has no verified checkpoint manifest: {directory}; preserve it and choose a new directory.")
        manifest = _read_json(manifest_path)
        if (manifest.get("schema_version") != SCHEMA_VERSION
                or manifest.get("status") != "completed"
                or manifest.get("run_identity_sha256") != self.identity_sha256
                or manifest.get("fit_identity") != identity
                or manifest.get("fit_identity_sha256") != configuration_hash(identity)):
            raise CheckpointError(f"Checkpoint identity mismatch at {directory}")
        hashes = manifest.get("output_sha256")
        required = {"model.npz", "training_losses.tsv", "model_diagnostics.json",
                    "latent_phase_diagnostics.npz", "fit_identity.json"}
        if not isinstance(hashes, dict) or not required.issubset(hashes):
            raise CheckpointError(f"Checkpoint lacks required output hashes: {directory}")
        for name, expected in hashes.items():
            path = _safe_file(directory, name)
            if file_digest(path) != expected:
                raise CheckpointError(f"Checkpoint output missing/altered: {path}")
        actual = _output_hashes(directory)
        if set(actual) != set(hashes):
            raise CheckpointError(f"Checkpoint output inventory changed at {directory}")

    @staticmethod
    def _load(directory):
        from .model import CircularAutoencoder, FitResult
        with np.load(directory / "latent_phase_diagnostics.npz", allow_pickle=False) as arrays:
            latent = {name: arrays[name].copy() for name in
                      ["phase_rad", "phase_valid_mask", "latent_radius", "latent"]}
        return FitResult(model=CircularAutoencoder.load(directory / "model.npz"),
            phases=latent["phase_rad"], phase_valid_mask=latent["phase_valid_mask"],
            latent_radius=latent["latent_radius"], latent=latent["latent"],
            history=pd.read_csv(directory / "training_losses.tsv", sep="\t"),
            diagnostics=_read_json(directory / "model_diagnostics.json"))

    def fit(self, directory, identity, fitter, saver):
        if self._lock is None:
            raise RuntimeError("CheckpointStore must be used as a context manager")
        directory, job = self._job_path(directory)
        identity = json_ready({"job": job, **identity})
        if directory.exists():
            if not self.resume:
                raise CheckpointError(f"Refusing to overwrite existing fit: {directory}")
            self._verify(directory, identity)
            result = self._load(directory)
            self.resumed += 1
            self._progress(job, "resumed")
            return result
        attempts = self.root / "_incomplete"
        if attempts.is_symlink():
            raise CheckpointError(f"Symlink checkpoint attempt directory forbidden: {attempts}")
        attempts.mkdir(exist_ok=True)
        temporary = attempts / uuid4().hex
        temporary.mkdir()
        write_json(temporary / "fit_identity.json", identity)
        self._progress(job, "running", attempt=temporary.relative_to(self.root).as_posix())
        try:
            result = fitter()
            saver(result, temporary)
            hashes = _output_hashes(temporary)
            required = {"model.npz", "training_losses.tsv", "model_diagnostics.json",
                        "latent_phase_diagnostics.npz", "fit_identity.json"}
            if not required.issubset(hashes):
                raise CheckpointError("Fit saver did not write the required standard FitResult outputs")
            write_json(temporary / "fit_checkpoint.json", {"schema_version": SCHEMA_VERSION,
                "status": "completed", "run_identity_sha256": self.identity_sha256,
                "fit_identity": identity, "fit_identity_sha256": configuration_hash(identity),
                "output_sha256": hashes, "completed_utc": utc_now()})
            directory.parent.mkdir(parents=True, exist_ok=True)
            if directory.exists():
                raise CheckpointError(f"Fit directory appeared during execution: {directory}")
            temporary.rename(directory)
            self.executed += 1
            self._progress(job, "completed")
            return result
        except BaseException as error:
            if temporary.exists():
                write_json(temporary / "interrupted.json", {"job": job,
                    "error": f"{type(error).__name__}: {error}", "updated_utc": utc_now(),
                    "status": "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed"})
            self._progress(job, "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed")
            raise

    def _progress(self, job, status, **extra):
        write_json(self.root / "checkpoint_progress.json", {
            "run_identity_sha256": self.identity_sha256, "current_job": job,
            "status": status, "fits_executed_this_invocation": self.executed,
            "fits_resumed_this_invocation": self.resumed, "updated_utc": utc_now(), **extra})
