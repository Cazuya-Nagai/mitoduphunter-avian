"""Command-line interface (`mitoduphunter`) for MitoDupHunter-Avian v3.1.0."""
from __future__ import annotations

import argparse
import json
import logging
from dataclasses import asdict
from pathlib import Path
from typing import List, Optional

from Bio import SeqIO

from . import __version__
from .annotator import audit_mitogenome_sequence
from .deps import assert_preflight_dependencies, check_dependencies
from .resources import get_avian_nd6_bait_kmers, verify_bundled_data_files
from .scanner import scan_avian_mitogenome_v31, stream_ena_fastq_subset


def _setup_logger() -> logging.Logger:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    return logging.getLogger("mitoduphunter")


def build_cli() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="mitoduphunter",
        description=(
            f"MitoDupHunter-Avian v{__version__}: Standalone Avian Mitogenome Collapsed Duplication, "
            "ND6-Rescue & Completeness QC Engine (Class Aves)."
        ),
    )
    p.add_argument("--version", action="version", version=f"mitoduphunter-avian {__version__}")
    sub = p.add_subparsers(dest="subcommand", required=True)

    pc = sub.add_parser(
        "check-deps",
        help="Verify external binaries (minimap2, blastn, blastx, makeblastdb, nhmmer) and bundled avian reference data.",
    )
    pc.add_argument("--json", action="store_true", help="Emit dependency report as JSON.")

    pa = sub.add_parser(
        "audit-assembly",
        help="Re-annotate an assembled avian mitogenome FASTA into canonical gene orders (GO-1..GO-5) and QC flags.",
    )
    pa.add_argument("--fasta", type=Path, required=True, help="Assembled avian mitogenome FASTA.")
    pa.add_argument("--order", type=str, default="", help="Avian taxonomic order (e.g. Charadriiformes).")
    pa.add_argument("--long-read", action="store_true", help="Mark input assembly as verified single-molecule long-read.")
    pa.add_argument("--out-json", type=Path, default=None, help="Optional JSON output path.")

    ps = sub.add_parser(
        "scan-reads",
        help="Run v3.1.0 Avian Structural, Completeness, ND6-Rescue & Local-Graph Scan on paired-end Illumina FASTQ or ENA run.",
    )
    ps.add_argument("--fasta", type=Path, required=True, help="Assembled avian mitogenome FASTA to audit.")
    ps.add_argument("--r1", type=Path, default=None, help="Forward (or single-end) Illumina FASTQ(.gz/.bz2).")
    ps.add_argument("--r2", type=Path, default=None, help="Reverse paired-end Illumina FASTQ(.gz/.bz2).")
    ps.add_argument("--ena-run", type=str, default="", help="Stream synchronized reads directly from EBI ENA (`SRR*`/`ERR*`/`DRR*`).")
    ps.add_argument("--max-stream-pairs", type=int, default=450000, help="Max read pairs when using --ena-run (default: 450000).")
    ps.add_argument("--prefilter-wgs", action="store_true", help="Fast 19-mer avian mitochondrial bait pre-filter for whole-genome FASTQs.")
    ps.add_argument("--sample-id", type=str, default="avian_sample", help="Output filename prefix (default: avian_sample).")
    ps.add_argument("--order", type=str, default="", help="Avian taxonomic order (e.g. Charadriiformes, Suliformes).")
    ps.add_argument("--min-depth", type=float, default=10.0, help="Minimum single-copy backbone depth (default: 10.0x; >=15x recommended).")
    ps.add_argument("--threads", type=int, default=4, help="Threads for minimap2 (default: 4).")
    ps.add_argument("--out-dir", type=Path, required=True, help="Output directory for summary.json, windows.tsv, junction_contigs.fasta & diagnostic.png.")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_cli()
    args = parser.parse_args(argv)
    logger = _setup_logger()

    if args.subcommand == "check-deps":
        ok_bins, statuses = check_dependencies(require_ena_tools=False)
        data_sizes = verify_bundled_data_files()
        n_nd6_kmers = len(get_avian_nd6_bait_kmers(k=17))
        payload = {
            "tool_version": __version__,
            "all_required_ok": ok_bins,
            "bundled_data_bytes": data_sizes,
            "bundled_nd6_17mer_count": n_nd6_kmers,
            "binaries": [asdict(s) for s in statuses],
        }
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            print(f"MitoDupHunter-Avian v{__version__} — Dependency & Bundled Data Check")
            print("-" * 86)
            for s in statuses:
                tag = "OK" if s.found else ("MISSING (REQUIRED)" if s.required else "MISSING (optional)")
                req_lbl = "required" if s.required else "optional"
                print(f"  [{tag:18s}] {s.name:12s} ({req_lbl}) -> {s.resolved_path} [{s.version_info}]")
            print("-" * 86)
            print(f"  [OK] Bundled avian reference data verified ({sum(data_sizes.values()):,} bytes; {n_nd6_kmers:,} conserved ND6 17-mers)")
            print(f"  OVERALL STATUS: {'READY' if ok_bins else 'MISSING REQUIRED DEPENDENCIES'}")
        return 0 if ok_bins else 1

    if args.subcommand == "audit-assembly":
        assert_preflight_dependencies(require_ena_tools=False)
        rec = next(SeqIO.parse(str(args.fasta), "fasta"))
        aud, _ = audit_mitogenome_sequence(
            rec.id, str(rec.seq), logger=logger, taxon_order=args.order, is_short_read=not args.long_read
        )
        txt = json.dumps(asdict(aud), indent=2)
        print(txt)
        if args.out_json:
            args.out_json.parent.mkdir(parents=True, exist_ok=True)
            args.out_json.write_text(txt + "\n", encoding="utf-8")
        return 0

    if args.subcommand == "scan-reads":
        assert_preflight_dependencies(require_ena_tools=False)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        if args.ena_run:
            r1_p, r2_p = stream_ena_fastq_subset(args.ena_run, args.max_stream_pairs, args.out_dir, logger)
        elif args.r1 is not None:
            r1_p, r2_p = args.r1, args.r2
        else:
            parser.error("Provide either `--r1` (and optional `--r2`) or `--ena-run`.")
        res = scan_avian_mitogenome_v31(
            sample_id=args.sample_id,
            assembly_fasta=args.fasta,
            r1_path=r1_p,
            r2_path=r2_p,
            out_dir=args.out_dir,
            logger=logger,
            taxon_order=args.order,
            threads=args.threads,
            min_depth=args.min_depth,
            prefilter_wgs=args.prefilter_wgs,
        )
        print(json.dumps(asdict(res), indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
