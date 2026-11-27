"""Portable external binary discovery and pre-flight dependency verification."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

REQUIRED_BINARIES: tuple[tuple[str, tuple[str, ...], str], ...] = (
    ("minimap2", ("--version",), "Circular short-read & self-homology alignment"),
    ("blastn", ("-version",), "Avian tRNA/12S landmark & high-complexity self-BLAST"),
    ("blastx", ("-version",), "Vertebrate mitochondrial (gencode=2) PCG landmark chaining"),
    ("makeblastdb", ("-version",), "One-time compilation of bundled avian BLAST anchor DBs"),
    ("nhmmer", ("-h",), "Avian control-region conserved-domain profile HMM scan"),
)

OPTIONAL_BINARIES: tuple[tuple[str, tuple[str, ...], str], ...] = (
    ("curl", ("--version",), "Direct EBI ENA FASTQ byte-range streaming (--ena-run)"),
    ("gzip", ("--version",), "Stream decompression for --ena-run"),
)


@dataclass
class DependencyStatus:
    name: str
    required: bool
    found: bool
    resolved_path: str
    version_info: str
    purpose: str


def resolve_binary(name: str) -> str:
    """Portably locate an external bioinformatics executable without hardcoded user paths.

    Search priority:
      1. `$MITO_DUP_HUNTER_BIN/<name>` (explicit environment override directory)
      2. System `PATH` (`shutil.which`)
      3. Active Python / Conda environment `bin` (`sys.prefix/bin` or `Scripts` on Windows)
    """
    exts = ("", ".exe") if os.name == "nt" else ("",)
    env_override = os.environ.get("MITO_DUP_HUNTER_BIN", "").strip()
    if env_override:
        for ext in exts:
            cand = Path(env_override) / f"{name}{ext}"
            if cand.is_file() and os.access(cand, os.X_OK):
                return str(cand)

    found_path = shutil.which(name)
    if found_path:
        return found_path

    for sub in ("bin", "Scripts", "Library/bin"):
        for ext in exts:
            conda_cand = Path(sys.prefix) / sub / f"{name}{ext}"
            if conda_cand.is_file() and os.access(conda_cand, os.X_OK):
                return str(conda_cand)

    raise FileNotFoundError(
        f"Required executable `{name}` was not found on PATH, `{sys.prefix}/bin`, or `$MITO_DUP_HUNTER_BIN`.\n"
        f"Install dependencies via Bioconda/mamba: `mamba install -c conda-forge -c bioconda minimap2 blast hmmer`\n"
        f"or run `mitoduphunter check-deps` for full diagnostics."
    )


def _probe_version(bin_path: str, ver_args: tuple[str, ...]) -> str:
    try:
        proc = subprocess.run(
            [bin_path, *ver_args],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=10,
            check=False,
        )
        for ln in (proc.stdout or "").splitlines():
            s = ln.strip()
            if s and not s.startswith("#") and "Usage:" not in s:
                return s[:90]
            if s.startswith("# HMMER"):
                return s.lstrip("# ").strip()[:90]
        return "available"
    except Exception as exc:
        return f"probe_error ({exc})"


def check_dependencies(require_ena_tools: bool = False) -> tuple[bool, List[DependencyStatus]]:
    """Inspect all required and optional external binaries and return `(all_required_ok, statuses)`."""
    statuses: List[DependencyStatus] = []
    all_ok = True

    for name, vargs, purpose in REQUIRED_BINARIES:
        try:
            bpath = resolve_binary(name)
            ver = _probe_version(bpath, vargs)
            statuses.append(DependencyStatus(name, True, True, bpath, ver, purpose))
        except FileNotFoundError:
            all_ok = False
            statuses.append(DependencyStatus(name, True, False, "NOT_FOUND", "missing", purpose))

    for name, vargs, purpose in OPTIONAL_BINARIES:
        req = require_ena_tools
        try:
            bpath = resolve_binary(name)
            ver = _probe_version(bpath, vargs)
            statuses.append(DependencyStatus(name, req, True, bpath, ver, purpose))
        except FileNotFoundError:
            if req:
                all_ok = False
            statuses.append(DependencyStatus(name, req, False, "NOT_FOUND", "missing", purpose))

    return all_ok, statuses


def assert_preflight_dependencies(require_ena_tools: bool = False) -> None:
    """Raise a clear RuntimeError before execution if any required binary is missing."""
    ok, statuses = check_dependencies(require_ena_tools=require_ena_tools)
    if not ok:
        missing = [s.name for s in statuses if s.required and not s.found]
        raise RuntimeError(
            f"Missing required external executable(s): {', '.join(missing)}.\n"
            "Install via Bioconda/mamba:\n"
            "  mamba install -c conda-forge -c bioconda minimap2 blast hmmer curl\n"
            "Run `mitoduphunter check-deps` to inspect resolved paths."
        )
