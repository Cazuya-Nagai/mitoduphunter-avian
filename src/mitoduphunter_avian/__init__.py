"""MitoDupHunter-Avian v3.1.0: Standalone Avian Mitogenome Collapsed Duplication & Completeness QC Engine."""
from __future__ import annotations

__version__ = "3.1.0"

from .annotator import (
    AssemblyAuditResult,
    AvianLandmarks,
    annotate_avian_landmarks_v31,
    audit_mitogenome_sequence,
    classify_canonical_5pattern,
)
from .deps import DependencyStatus, check_dependencies, resolve_binary
from .scanner import AvianScanResultV3, SeamCluster, scan_avian_mitogenome_v31

__all__ = [
    "__version__",
    "AssemblyAuditResult",
    "AvianLandmarks",
    "AvianScanResultV3",
    "DependencyStatus",
    "SeamCluster",
    "annotate_avian_landmarks_v31",
    "audit_mitogenome_sequence",
    "check_dependencies",
    "classify_canonical_5pattern",
    "resolve_binary",
    "scan_avian_mitogenome_v31",
]
