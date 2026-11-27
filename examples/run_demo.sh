#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${1:-${SCRIPT_DIR}/demo_output}"

echo "[1/3] Checking external dependencies and bundled avian anchors..."
mitoduphunter check-deps

echo "[2/3] Auditing demo assembly gene order (sequence-only)..."
mitoduphunter audit-assembly \
  --fasta "${SCRIPT_DIR}/demo_collapsed_gofd.fasta" \
  --order Charadriiformes \
  --out-json "${OUT_DIR}/demo_assembly_audit.json"

echo "[3/3] Scanning paired-end Illumina reads (~25x) for hidden collapsed duplication..."
mitoduphunter scan-reads \
  --fasta "${SCRIPT_DIR}/demo_collapsed_gofd.fasta" \
  --r1 "${SCRIPT_DIR}/demo_R1.fastq.gz" \
  --r2 "${SCRIPT_DIR}/demo_R2.fastq.gz" \
  --order Charadriiformes \
  --sample-id demo_collapsed_gofd \
  --threads 2 \
  --out-dir "${OUT_DIR}"

echo "Demo complete! Summary written to: ${OUT_DIR}/demo_collapsed_gofd.summary.json"
