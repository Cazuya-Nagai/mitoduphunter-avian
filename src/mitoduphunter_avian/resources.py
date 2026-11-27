"""Bundled avian reference anchor & conserved ND6 17-mer loader using `importlib.resources`."""
from __future__ import annotations

import hashlib
import importlib.resources as pkg_resources
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, Optional, Tuple

from Bio import SeqIO

from .deps import resolve_binary

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_ND6_BAIT_KMERS_CACHE: Optional[set[str]] = None
_ANCHOR_CACHE_MEMO: Optional[Tuple[Path, Dict[str, Path]]] = None

BUNDLED_FILES = (
    "anchors_prot.faa",
    "anchors_nucl.fna",
    "avian_cr_core.hmm",
    "avian_nd6_refs.fna",
)


def revcomp(s: str) -> str:
    return s.translate(RC_TABLE)[::-1]


def verify_bundled_data_files() -> Dict[str, int]:
    """Verify all 4 bundled reference files exist inside `mitoduphunter_avian.data` and return byte sizes."""
    data_pkg = pkg_resources.files("mitoduphunter_avian.data")
    sizes: Dict[str, int] = {}
    for fname in BUNDLED_FILES:
        ref = data_pkg.joinpath(fname)
        raw = ref.read_bytes()
        if len(raw) < 100:
            raise RuntimeError(f"Bundled resource `{fname}` is missing or truncated ({len(raw)} bytes).")
        sizes[fname] = len(raw)
    return sizes


def _default_cache_root(content_digest: str) -> Path:
    override = os.environ.get("MITODUPHUNTER_CACHE_DIR", "").strip()
    if override:
        base = Path(override)
    else:
        xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
        if xdg:
            base = Path(xdg) / "mitoduphunter_avian"
        else:
            try:
                home_cache = Path.home() / ".cache" / "mitoduphunter_avian"
                home_cache.mkdir(parents=True, exist_ok=True)
                base = home_cache
            except Exception:
                base = Path(tempfile.gettempdir()) / "mitoduphunter_avian"
    target = base / f"v31_{content_digest[:12]}"
    target.mkdir(parents=True, exist_ok=True)
    return target


def ensure_cached_anchors() -> Tuple[Path, Dict[str, Path]]:
    """Materialize bundled avian anchor files and compile local BLAST databases on first use."""
    global _ANCHOR_CACHE_MEMO
    if _ANCHOR_CACHE_MEMO is not None:
        root, d = _ANCHOR_CACHE_MEMO
        if (d["prot_db"].parent / "prot_db.pin").exists() and (d["nucl_db"].parent / "nucl_db.nin").exists():
            return _ANCHOR_CACHE_MEMO

    data_pkg = pkg_resources.files("mitoduphunter_avian.data")
    h = hashlib.sha256()
    payloads: Dict[str, bytes] = {}
    for fname in ("anchors_prot.faa", "anchors_nucl.fna", "avian_cr_core.hmm"):
        b = data_pkg.joinpath(fname).read_bytes()
        payloads[fname] = b
        h.update(b)

    cache_root = _default_cache_root(h.hexdigest())
    anchor_dir = cache_root / "anchor_dbs"
    anchor_dir.mkdir(parents=True, exist_ok=True)

    prot_fa = anchor_dir / "anchors_prot.faa"
    nucl_fa = anchor_dir / "anchors_nucl.fna"
    cr_hmm = anchor_dir / "avian_cr_core.hmm"
    prot_db = anchor_dir / "prot_db"
    nucl_db = anchor_dir / "nucl_db"

    if not prot_fa.exists():
        prot_fa.write_bytes(payloads["anchors_prot.faa"])
    if not nucl_fa.exists():
        nucl_fa.write_bytes(payloads["anchors_nucl.fna"])
    if not cr_hmm.exists():
        cr_hmm.write_bytes(payloads["avian_cr_core.hmm"])

    makeblastdb_bin = resolve_binary("makeblastdb")
    if not (anchor_dir / "prot_db.pin").exists():
        subprocess.run(
            [makeblastdb_bin, "-in", str(prot_fa), "-dbtype", "prot", "-out", str(prot_db)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
        )
    if not (anchor_dir / "nucl_db.nin").exists():
        subprocess.run(
            [makeblastdb_bin, "-in", str(nucl_fa), "-dbtype", "nucl", "-out", str(nucl_db)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
        )

    anchors = {
        "prot_fa": prot_fa,
        "nucl_fa": nucl_fa,
        "prot_db": prot_db,
        "nucl_db": nucl_db,
        "cr_hmm": cr_hmm,
    }
    _ANCHOR_CACHE_MEMO = (cache_root, anchors)
    return cache_root, anchors


def get_avian_nd6_bait_kmers(k: int = 17) -> set[str]:
    """Load conserved pan-avian `ND6` 17-mer set from bundled `avian_nd6_refs.fna`."""
    global _ND6_BAIT_KMERS_CACHE
    if _ND6_BAIT_KMERS_CACHE is not None and k == 17:
        return _ND6_BAIT_KMERS_CACHE

    data_pkg = pkg_resources.files("mitoduphunter_avian.data")
    nd6_text = data_pkg.joinpath("avian_nd6_refs.fna").read_text(encoding="utf-8")
    kmers: set[str] = set()
    import io
    for rec in SeqIO.parse(io.StringIO(nd6_text), "fasta"):
        sq = str(rec.seq).upper()
        if 450 <= len(sq) <= 600:
            for st in (sq, revcomp(sq)):
                for i in range(len(st) - k + 1):
                    sub = st[i : i + k]
                    if "N" not in sub:
                        kmers.add(sub)
    if not kmers:
        raise RuntimeError("Bundled `avian_nd6_refs.fna` yielded zero ND6 bait k-mers!")
    if k == 17:
        _ND6_BAIT_KMERS_CACHE = kmers
    return kmers
