"""Run provenance.

Every run writes one ``run_manifest.json`` recording what was run, on what,
with which code and which tools, and what came out.  The manifest is written
at the start with ``status: running`` and rewritten at the end with
``status: completed`` or ``status: failed``; an interrupted run therefore
leaves evidence that it was interrupted rather than a directory that looks
finished.

Beyond what the lab's earlier ``scan_parameters.json`` held (inputs and their
checksums, thresholds, minimap2 settings, calling rule), the manifest also
records the thread count, the minimap2 version and binary hash, the exact
command line, start and end times, a hash of the package source and hashes
of the outputs.  ``code_sha256`` normalises line endings, so a checkout on
Windows and one on Linux give the same value.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import __version__


def file_sha256(path: str | Path, block: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(block):
            h.update(chunk)
    return h.hexdigest()


def code_sha256() -> str:
    """Hash of every ``.py`` file in this package, in path order.

    Pins the analysis to the exact source that produced it.  Nothing in this
    package writes to its own source tree, so the hash stays meaningful.
    """
    root = Path(__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(root.rglob("*.py")):
        rel = p.relative_to(root).as_posix()
        if rel.startswith("tests/"):
            continue  # the shipped test suite is not analysis code
        h.update(rel.encode())
        h.update(p.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def tool_version(name: str, args: list[str] | None = None) -> dict[str, Any]:
    exe = shutil.which(name)
    if not exe:
        return {"name": name, "present": False}
    info: dict[str, Any] = {"name": name, "present": True, "path": exe}
    with contextlib.suppress(OSError):
        info["sha256"] = file_sha256(exe)
    try:
        out = subprocess.run(
            [exe, *(args or ["--version"])],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        info["version"] = (out.stdout or out.stderr).strip().splitlines()[0][:200]
    except (subprocess.SubprocessError, OSError, IndexError):
        info["version"] = None
    return info


def _package_versions() -> dict[str, str | None]:
    from importlib import metadata

    out: dict[str, str | None] = {}
    for name in ("PyYAML", "matplotlib"):
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


@dataclass(slots=True)
class RunManifest:
    """Accumulates provenance for one run and writes it atomically."""

    outdir: Path
    command: str
    parameters: dict[str, Any] = field(default_factory=dict)
    inputs: dict[str, Any] = field(default_factory=dict)
    outputs: dict[str, Any] = field(default_factory=dict)
    tools: dict[str, Any] = field(default_factory=dict)
    metrics: dict[str, Any] = field(default_factory=dict)
    status: str = "running"
    error: str | None = None
    started_at: float = field(default_factory=time.time)
    finished_at: float | None = None

    @classmethod
    def start(
        cls,
        outdir: str | Path,
        *,
        parameters: dict[str, Any] | None = None,
        tools: list[str] | None = None,
        command: str | None = None,
    ) -> RunManifest:
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        m = cls(
            outdir=outdir,
            command=command if command is not None else " ".join(sys.argv),
            parameters=dict(parameters or {}),
        )
        for t in tools or []:
            m.tools[t] = tool_version(t)
        m.write()
        return m

    def add_input(self, label: str, path: str | Path) -> None:
        p = Path(path)
        self.inputs[label] = {
            "path": str(p.resolve()),
            "bytes": p.stat().st_size if p.exists() else None,
            "sha256": file_sha256(p) if p.is_file() else None,
        }

    def add_output(self, label: str, path: str | Path, *, hash_it: bool = True) -> None:
        p = Path(path)
        self.outputs[label] = {
            "path": str(p.resolve()),
            "exists": p.exists(),
            "bytes": p.stat().st_size if p.exists() else None,
            "sha256": file_sha256(p) if (hash_it and p.is_file()) else None,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "nplasmid/run_manifest/1",
            "nplasmid_version": __version__,
            "code_sha256": code_sha256(),
            "status": self.status,
            "error": self.error,
            "command": self.command,
            "started_at": time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(self.started_at)),
            "finished_at": (
                time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(self.finished_at))
                if self.finished_at
                else None
            ),
            "elapsed_sec": (
                round(self.finished_at - self.started_at, 3) if self.finished_at else None
            ),
            "environment": {
                "python": sys.version.split()[0],
                "platform": platform.platform(),
                "cpu_count": os.cpu_count(),
                "packages": _package_versions(),
            },
            "tools": self.tools,
            "parameters": self.parameters,
            "inputs": self.inputs,
            "outputs": self.outputs,
            "metrics": self.metrics,
        }

    def write(self) -> Path:
        path = self.outdir / "run_manifest.json"
        tmp = path.with_suffix(".json.tmp")
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(self.to_dict(), indent=2, ensure_ascii=False))
        tmp.replace(path)
        return path

    def finish(self, status: str = "completed", error: str | None = None) -> Path:
        self.status = status
        self.error = error
        self.finished_at = time.time()
        return self.write()
