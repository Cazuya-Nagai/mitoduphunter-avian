"""Self-contained avian mitochondrial `trnF` rotator, 5-pattern GO-1..GO-5 classifier,
and v3.1.0 vertebrate-mitochondrial (`gencode=2`) landmark chain annotator.

Zero external repository couplings; all binaries resolved portably via `resolve_binary()`.
"""
from __future__ import annotations

import re
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from Bio.Seq import Seq

from .deps import resolve_binary
from .resources import ensure_cached_anchors

GO_FD_HIGH_RISK_ORDERS = {
    "Charadriiformes", "Suliformes", "Procellariiformes", "Pelecaniformes",
    "Sphenisciformes", "Ciconiiformes", "Gruiformes", "Psittaciformes",
    "Podicipediformes", "Apodiformes", "Apterygiformes", "Tinamiformes",
}


@dataclass
class Hit:
    feature: str
    kind: str
    start: int
    end: int
    strand: int
    score: float
    qcov: float
    s_start: int = 0
    s_end: int = 0
    ref_len: int = 0
    note: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class AssemblyAuditResult:
    record_id: str
    length_bp: int
    n_bases: int
    canonical_gene_order: str
    evolutionary_history: str
    detailed_copy_class: str
    window_gene_order: str
    terminal_self_overlap_bp: int
    cr_max_length_bp: int
    cyb_end_rotated: int
    nd6_start_rotated: int
    cr_start_rotated: int
    qc_flags: List[str]


@dataclass
class AvianLandmarks:
    L: int
    cyb_start: int
    cyb_end: int
    trnt_start: int
    trnt_end: int
    trnp_start: int
    trnp_end: int
    nd6_start: int
    nd6_end: int
    trne_start: int
    trne_end: int
    cr_start: int
    cr_end: int
    upstream_cr_intervals: List[Tuple[int, int]]
    canonical_go: str
    window_gene_order: str
    detailed_copy_class: str
    already_uncollapsed_2cr: bool


def run_cmd(cmd: List[str], cwd: Optional[Path] = None) -> str:
    res = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    return res.stdout


def merge_collinear_frameshifted_pcgs(hits: List[Hit], max_gap_bp: int = 150) -> List[Hit]:
    out: List[Hit] = []
    by_gene: Dict[str, List[Hit]] = {}
    for h in hits:
        by_gene.setdefault(h.feature, []).append(h)

    for gene, ghits in by_gene.items():
        ghits = sorted(ghits, key=lambda x: x.start)
        merged: List[Hit] = []
        for cur in ghits:
            if not merged:
                merged.append(cur)
                continue
            prev = merged[-1]
            gap = cur.start - prev.end
            if prev.strand == cur.strand and -30 <= gap <= max_gap_bp:
                if prev.strand == 1:
                    aa_overlap = prev.s_end - cur.s_start
                    collinear = cur.s_end > prev.s_end and aa_overlap < 25
                else:
                    aa_overlap = cur.s_end - prev.s_start
                    collinear = prev.s_end > cur.s_end and aa_overlap < 25
                if collinear:
                    new_s_start = min(prev.s_start, cur.s_start)
                    new_s_end = max(prev.s_end, cur.s_end)
                    ref_aa = max(prev.ref_len, cur.ref_len, 1)
                    new_qcov = (new_s_end - new_s_start + 1) / ref_aa
                    new_kind = "PCG" if new_qcov >= 0.75 else "psi_PCG"
                    merged[-1] = Hit(
                        feature=gene,
                        kind=new_kind,
                        start=prev.start,
                        end=cur.end,
                        strand=prev.strand,
                        score=prev.score + cur.score,
                        qcov=new_qcov,
                        s_start=new_s_start,
                        s_end=new_s_end,
                        ref_len=ref_aa,
                        note="frameshift_merged",
                    )
                    continue
            merged.append(cur)
        out.extend(merged)
    return sorted(out, key=lambda x: x.start)


def cluster_best_loci(raw_hits: List[Hit], min_overlap_frac: float = 0.4) -> List[Hit]:
    sorted_hits = sorted(raw_hits, key=lambda h: h.score, reverse=True)
    kept: List[Hit] = []
    for cand in sorted_hits:
        overlaps = False
        for k in kept:
            if k.feature == cand.feature or (k.kind.endswith("tRNA") and cand.kind.endswith("tRNA")):
                ov = max(0, min(k.end, cand.end) - max(k.start, cand.start))
                min_len = max(1, min(k.length, cand.length))
                if ov / min_len >= min_overlap_frac:
                    overlaps = True
                    break
        if not overlaps:
            kept.append(cand)
    return sorted(kept, key=lambda h: h.start)


def normalize_and_rotate(seq_str: str, anchors: Dict[str, Path], tmp_dir: Path) -> Tuple[str, str]:
    seq_upper = seq_str.upper()
    L = len(seq_upper)
    q_fa = tmp_dir / "raw_query.fna"
    q_fa.write_text(f">q\n{seq_upper}\n", encoding="utf-8")

    blastx_bin = resolve_binary("blastx")
    blastn_bin = resolve_binary("blastn")

    out = run_cmd(
        [
            blastx_bin,
            "-query", str(q_fa),
            "-db", str(anchors["prot_db"]),
            "-evalue", "1e-10",
            "-outfmt", "6 qstart qend sseqid bitscore",
        ]
    )
    plus_bits = 0.0
    minus_bits = 0.0
    for line in out.strip().splitlines():
        qs, qe, sid, bits = line.split("\t")
        gene = sid.split("__")[0]
        if gene in ("COX1", "CYB", "ND5"):
            if int(qs) < int(qe):
                plus_bits += float(bits)
            else:
                minus_bits += float(bits)

    strand_note = "original(+)"
    if minus_bits > plus_bits:
        seq_upper = str(Seq(seq_upper).reverse_complement())
        strand_note = "reverse_complemented_to(+)"

    doubled = seq_upper + seq_upper[:4000]
    d_fa = tmp_dir / "doubled.fna"
    d_fa.write_text(f">d\n{doubled}\n", encoding="utf-8")
    nout = run_cmd(
        [
            blastn_bin,
            "-task", "blastn",
            "-word_size", "7",
            "-evalue", "1e-4",
            "-dust", "no",
            "-query", str(d_fa),
            "-db", str(anchors["nucl_db"]),
            "-outfmt", "6 qstart qend sstart send sseqid bitscore length",
        ]
    )

    best_trnf: Optional[Tuple[float, int]] = None
    best_rrns: Optional[Tuple[float, int]] = None
    for line in nout.strip().splitlines():
        qs, qe, ss, se, sid, bits, alen = line.split("\t")
        qs_i, qe_i, ss_i, se_i = int(qs), int(qe), int(ss), int(se)
        bits_f = float(bits)
        feat = sid.split("__")[0]
        if qs_i >= qe_i or ss_i >= se_i:
            continue
        origin_0 = (qs_i - 1) - (ss_i - 1)
        origin_mod = origin_0 % L
        if feat == "trnF" and int(alen) >= 45:
            if best_trnf is None or bits_f > best_trnf[0]:
                best_trnf = (bits_f, origin_mod)
        elif feat == "rrnS5p" and int(alen) >= 120:
            approx_trnf = (origin_mod - 70) % L
            if best_rrns is None or bits_f > best_rrns[0]:
                best_rrns = (bits_f, approx_trnf)

    if best_trnf is not None:
        rot_idx = best_trnf[1]
        rot_note = f"{strand_note};rotated_to_trnF@{rot_idx+1}"
    elif best_rrns is not None:
        rot_idx = best_rrns[1]
        rot_note = f"{strand_note};rotated_to_rrnS_minus70@{rot_idx+1}"
    else:
        rot_idx = 0
        rot_note = f"{strand_note};unrotated_no_trnF_hit"

    rotated = seq_upper[rot_idx:] + seq_upper[:rot_idx]
    return rotated, rot_note


def annotate_and_classify_record(
    rec_id: str,
    raw_seq: str,
    evidence_tier: str,
    anchors: Dict[str, Path],
    work_root: Path,
    return_rotated_seq: bool = False,
) -> Any:
    blastx_bin = resolve_binary("blastx")
    blastn_bin = resolve_binary("blastn")
    nhmmer_bin = resolve_binary("nhmmer")

    with tempfile.TemporaryDirectory(dir=str(work_root)) as td:
        tmp = Path(td)
        rot_seq, rot_note = normalize_and_rotate(raw_seq, anchors, tmp)
        L = len(rot_seq)
        rot_fa = tmp / "rotated.fna"
        rot_fa.write_text(f">{rec_id}\n{rot_seq}\n", encoding="utf-8")

        raw_pcg_hits: List[Hit] = []
        pout = run_cmd(
            [
                blastx_bin,
                "-query", str(rot_fa),
                "-db", str(anchors["prot_db"]),
                "-evalue", "1e-5",
                "-seg", "no",
                "-outfmt", "6 qstart qend sstart send sseqid bitscore pident",
            ]
        )
        for line in pout.strip().splitlines():
            qs, qe, ss, se, sid, bits, _ = line.split("\t")
            gene, _, ref_aa_s = sid.split("__")
            if gene not in ("ND5", "CYB", "ND6"):
                continue
            ref_aa = int(ref_aa_s)
            qs_i, qe_i = int(qs), int(qe)
            ss_i, se_i = int(ss), int(se)
            strand = 1 if qs_i < qe_i else -1
            s0, e0 = min(qs_i, qe_i) - 1, max(qs_i, qe_i)
            s_min, s_max = min(ss_i, se_i), max(ss_i, se_i)
            aa_cov = (s_max - s_min + 1) / max(1, ref_aa)
            kind = "PCG" if aa_cov >= 0.75 else "psi_PCG"
            if (e0 - s0) >= 60:
                raw_pcg_hits.append(
                    Hit(gene, kind, s0, e0, strand, float(bits), aa_cov, s_start=s_min, s_end=s_max, ref_len=ref_aa)
                )

        pcg_hits = merge_collinear_frameshifted_pcgs(
            cluster_best_loci(raw_pcg_hits, min_overlap_frac=0.35), max_gap_bp=150
        )
        for gname in ("CYB", "ND6"):
            copies = [h for h in pcg_hits if h.feature == gname]
            if len(copies) > 1:
                max_len = max(c.length for c in copies)
                for c in copies:
                    if c.length < 0.80 * max_len and c.qcov < 0.85:
                        c.kind = "psi_PCG"

        raw_nucl_hits: List[Hit] = []
        nout = run_cmd(
            [
                blastn_bin,
                "-task", "blastn",
                "-word_size", "7",
                "-evalue", "1e-3",
                "-dust", "no",
                "-query", str(rot_fa),
                "-db", str(anchors["nucl_db"]),
                "-outfmt", "6 qstart qend sstart send sseqid bitscore pident",
            ]
        )
        for line in nout.strip().splitlines():
            qs, qe, ss, se, sid, bits, _ = line.split("\t")
            feat, _, ref_nt_s = sid.split("__")
            ref_nt = int(ref_nt_s)
            qs_i, qe_i, ss_i, se_i = int(qs), int(qe), int(ss), int(se)
            q_dir = 1 if qs_i < qe_i else -1
            s_dir = 1 if ss_i < se_i else -1
            strand = q_dir * s_dir
            s0, e0 = min(qs_i, qe_i) - 1, max(qs_i, qe_i)
            cov = (abs(se_i - ss_i) + 1) / max(1, ref_nt)
            if feat.startswith("trn"):
                if (e0 - s0) >= 38 and float(bits) >= 26.0:
                    kind = "tRNA" if cov >= 0.72 else "psi_tRNA"
                    raw_nucl_hits.append(Hit(feat, kind, s0, e0, strand, float(bits), cov))
            elif feat == "rrnS5p" and cov >= 0.5:
                raw_nucl_hits.append(Hit("rrnS", "rRNA", s0, e0, strand, float(bits), cov))

        nucl_hits = cluster_best_loci(raw_nucl_hits, min_overlap_frac=0.4)

        cyb_loci = [h for h in pcg_hits if h.feature == "CYB"]
        nd5_loci = [h for h in pcg_hits if h.feature == "ND5"]
        if cyb_loci:
            win_start = min(h.start for h in cyb_loci)
        elif nd5_loci:
            win_start = max(h.end for h in nd5_loci)
        else:
            win_start = max(0, L - 6000)

        win_feats = [
            h for h in (pcg_hits + nucl_hits)
            if h.end > win_start and h.start >= max(0, win_start - 200) and h.feature not in ("trnF", "rrnS", "ND5")
        ]
        win_feats.sort(key=lambda h: h.start)

        occupied: List[Tuple[int, int]] = []
        for h in win_feats:
            if h.kind in ("PCG", "psi_PCG", "tRNA", "psi_tRNA"):
                occupied.append((max(win_start, h.start), min(L, h.end)))
        occupied.sort()
        merged_occ: List[Tuple[int, int]] = []
        for s0, e0 in occupied:
            if not merged_occ or s0 > merged_occ[-1][1]:
                merged_occ.append((s0, e0))
            else:
                merged_occ[-1] = (merged_occ[-1][0], max(merged_occ[-1][1], e0))

        ncrs: List[Hit] = []
        cursor = win_start
        for s0, e0 in merged_occ:
            if s0 - cursor >= 60:
                ncrs.append(Hit(f"NCR{len(ncrs)+1}", "NCR", cursor, s0, 1, 0.0, 1.0))
            cursor = max(cursor, e0)
        if L - cursor >= 60:
            ncrs.append(Hit(f"NCR{len(ncrs)+1}", "NCR", cursor, L, 1, 0.0, 1.0))

        cr_hmm = anchors["cr_hmm"]
        win_seq = rot_seq[win_start:L]
        win_fa = tmp / "window.fna"
        win_fa.write_text(f">win\n{win_seq}\n", encoding="utf-8")

        hmm_intervals: List[Tuple[int, int, float, int]] = []
        if cr_hmm.exists() and len(win_seq) >= 200:
            tbl = tmp / "nhmmer.tbl"
            run_cmd(
                [
                    nhmmer_bin,
                    "--cpu", "1",
                    "--noali",
                    "-E", "1e-4",
                    "--tblout", str(tbl),
                    str(cr_hmm),
                    str(win_fa),
                ]
            )
            if tbl.exists():
                for line in tbl.read_text(encoding="utf-8").splitlines():
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    alifrom, alito = int(parts[6]), int(parts[7])
                    score = float(parts[13])
                    ali_len = abs(alito - alifrom) + 1
                    g_s = win_start + min(alifrom, alito) - 1
                    g_e = win_start + max(alifrom, alito)
                    if ali_len >= 120 and score >= 25.0:
                        hmm_intervals.append((g_s, g_e, score, ali_len))

        distinct_core_hmms: List[Tuple[int, int, float, int]] = []
        for cand in sorted(hmm_intervals, key=lambda x: x[2], reverse=True):
            if cand[3] < 280 or cand[2] < 45.0:
                continue
            if all(max(0, min(cand[1], k[1]) - max(cand[0], k[0])) < 100 for k in distinct_core_hmms):
                distinct_core_hmms.append(cand)

        for ncr in ncrs:
            best_hmm = 0.0
            for hs, he, hsc, _ in hmm_intervals:
                ov = max(0, min(ncr.end, he) - max(ncr.start, hs))
                if ov >= 70:
                    best_hmm = max(best_hmm, hsc)
            ncr.score = best_hmm
            ncr.note = f"len={ncr.length}bp" + (f",CR_HMM={best_hmm:.1f}" if best_hmm > 0 else "")

        self_out = run_cmd(
            [
                blastn_bin,
                "-task", "blastn",
                "-word_size", "11",
                "-dust", "yes",
                "-evalue", "1e-6",
                "-query", str(win_fa),
                "-subject", str(win_fa),
                "-outfmt", "6 qstart qend sstart send length pident bitscore",
            ]
        )
        off_diag_blocks: List[Tuple[int, int, int, int, int, float]] = []
        for line in self_out.strip().splitlines():
            qs, qe, ss, se, alen, pid, _ = line.split("\t")
            qs_i, qe_i, ss_i, se_i, alen_i = int(qs), int(qe), int(ss), int(se), int(alen)
            if qs_i < qe_i and ss_i < se_i and qs_i < ss_i:
                q_mid = 0.5 * (qs_i + qe_i)
                s_mid = 0.5 * (ss_i + se_i)
                ov = max(0, min(qe_i, se_i) - max(qs_i, ss_i))
                if alen_i >= 180 and abs(s_mid - q_mid) >= 250 and ov < 0.35 * alen_i:
                    off_diag_blocks.append(
                        (win_start + qs_i - 1, win_start + qe_i, win_start + ss_i - 1, win_start + se_i, alen_i, float(pid))
                    )

        max_dup_block_bp = max((b[4] for b in off_diag_blocks), default=0)
        max_dup_pident = max((b[5] for b in off_diag_blocks), default=0.0)

        ncr_homologous_pairs = 0
        within_single_ncr_dup = False
        for b_qs, b_qe, b_ss, b_se, b_len, _ in off_diag_blocks:
            if b_len >= 220:
                q_ncrs = [i for i, n in enumerate(ncrs) if max(0, min(n.end, b_qe) - max(n.start, b_qs)) >= 150]
                s_ncrs = [i for i, n in enumerate(ncrs) if max(0, min(n.end, b_se) - max(n.start, b_ss)) >= 150]
                if q_ncrs and s_ncrs:
                    if q_ncrs[0] != s_ncrs[0]:
                        ncr_homologous_pairs += 1
                    elif b_len >= 400:
                        within_single_ncr_dup = True

        for tname in ("trnT", "trnP", "trnE"):
            t_loci = [h for h in win_feats if h.feature == tname]
            if len(t_loci) == 1 and t_loci[0].kind == "psi_tRNA":
                t_loci[0].kind = "tRNA"

        n_cyb_intact = sum(1 for h in win_feats if h.feature == "CYB" and h.kind == "PCG")
        n_cyb_psi = sum(1 for h in win_feats if h.feature == "CYB" and h.kind == "psi_PCG")
        n_nd6_intact = sum(1 for h in win_feats if h.feature == "ND6" and h.kind == "PCG")
        n_nd6_psi = sum(1 for h in win_feats if h.feature == "ND6" and h.kind == "psi_PCG")
        trna_counts = {t: sum(1 for h in win_feats if h.feature == t) for t in ("trnT", "trnP", "trnE")}
        has_dup_genes_or_psi = (
            (n_cyb_intact + n_cyb_psi) > 1
            or (n_nd6_intact + n_nd6_psi) > 1
            or any(v > 1 for v in trna_counts.values())
        )
        has_psi_features = (n_cyb_psi + n_nd6_psi + sum(1 for h in win_feats if h.kind == "psi_tRNA")) > 0

        func_cr_ncrs = [n for n in ncrs if n.length >= 750 or (n.length >= 550 and n.score >= 45.0)]
        nd6_positions = [h.start for h in win_feats if h.feature == "ND6"]
        cr_upstream_of_nd6 = len(func_cr_ncrs) == 1 and bool(nd6_positions) and func_cr_ncrs[0].end <= max(nd6_positions)

        minor_ncrs = [
            n for n in ncrs
            if n not in func_cr_ncrs
            and (
                n.length >= 200
                or (n.length >= 80 and (n.score >= 25.0 or ncr_homologous_pairs > 0 or cr_upstream_of_nd6))
            )
        ]

        ordered_tokens = sorted(win_feats + ncrs, key=lambda h: h.start)
        gene_order_tokens = []
        for tok in ordered_tokens:
            if tok.kind == "NCR":
                lbl = f"{tok.feature}({tok.length}bp" + (",HMM+" if tok.score >= 35.0 else "") + ")"
            else:
                prefix = "psi_" if tok.kind.startswith("psi_") else ""
                sign = "+" if tok.strand > 0 else "-"
                lbl = f"{prefix}{tok.feature}({sign},{tok.length}bp)"
            gene_order_tokens.append(lbl)
        gene_order_str = " - ".join(gene_order_tokens) + " - trnF(+)"

        n_ambig = rot_seq.count("N")
        if L < 14000 or (n_ambig / max(1, L)) > 0.05 or len(ncrs) == 0 or len(func_cr_ncrs) == 0:
            detailed_class = "Ambiguous_or_QC_fail"
            three_state = "Ambiguous"
        elif len(func_cr_ncrs) >= 2:
            detailed_class = "2CR_complete_dup" if has_dup_genes_or_psi else "2CR_cr_focused"
            three_state = "2CR"
        elif len(func_cr_ncrs) == 1 and within_single_ncr_dup and len(distinct_core_hmms) >= 2:
            detailed_class = "2CR_complete_dup" if has_dup_genes_or_psi else "2CR_cr_focused"
            three_state = "2CR"
        elif len(func_cr_ncrs) == 1 and (len(minor_ncrs) >= 1 or has_dup_genes_or_psi or has_psi_features):
            detailed_class = "TDRL_intermediate" if (has_dup_genes_or_psi or has_psi_features) else "PsiCR_degenerated"
            three_state = "PsiCR"
        else:
            if evidence_tier == "Tier1_LongRead":
                detailed_class = "1CR_verified_longread"
                three_state = "1CR"
            else:
                detailed_class = "1CR_unverified_shortread_or_unknown"
                three_state = "1CR_unverified"

        out_dict = {
            "record_id": rec_id,
            "length_bp": L,
            "n_bases": n_ambig,
            "evidence_tier": evidence_tier,
            "detailed_class": detailed_class,
            "three_state": three_state,
            "n_func_cr": len(func_cr_ncrs),
            "n_minor_ncr": len(minor_ncrs),
            "ncr_lengths_bp": ";".join(str(n.length) for n in ncrs),
            "ncr_hmm_scores": ";".join(f"{n.score:.1f}" for n in ncrs),
            "max_dup_block_bp": max_dup_block_bp,
            "max_dup_pident": round(max_dup_pident, 2),
            "cyb_intact_psi": f"{n_cyb_intact}/{n_cyb_psi}",
            "nd6_intact_psi": f"{n_nd6_intact}/{n_nd6_psi}",
            "trna_T_P_E_counts": f"{trna_counts['trnT']}/{trna_counts['trnP']}/{trna_counts['trnE']}",
            "window_gene_order": gene_order_str,
            "rotation_note": rot_note,
        }
        if return_rotated_seq:
            return out_dict, rot_seq
        return out_dict


def classify_canonical_5pattern(r: Dict[str, str]) -> Tuple[str, str]:
    wgo = r["window_gene_order"]
    nd6_int, nd6_psi = [int(x) for x in r["nd6_intact_psi"].split("/")]
    tokens = [t.strip() for t in wgo.split(" - ")]

    nd6_idxs = [i for i, t in enumerate(tokens) if t.startswith("ND6(") or t.startswith("psi_ND6(")]
    ncr_info = []
    for i, t in enumerate(tokens):
        if t.startswith("NCR"):
            m = re.search(r"\((\d+)bp(,HMM\+)?\)", t)
            ln = int(m.group(1)) if m else 0
            hmm = bool(m.group(2)) if m else False
            ncr_info.append((i, ln, hmm))

    if (nd6_int + nd6_psi) >= 2:
        return "GO2_FullBlockDup_GO_FD", "Duplication_Derived"

    if not nd6_idxs:
        return "Other_Incomplete_ND6_Missing", "Ambiguous"

    nd6_pos = nd6_idxs[0]
    up_ncrs = [(i, ln, hmm) for (i, ln, hmm) in ncr_info if i < nd6_pos]
    dn_ncrs = [(i, ln, hmm) for (i, ln, hmm) in ncr_info if i > nd6_pos]

    up_max = max((ln for _, ln, _ in up_ncrs), default=0)
    dn_max = max((ln for _, ln, _ in dn_ncrs), default=0)
    up_func = any(hmm and ln >= 500 for _, ln, hmm in up_ncrs) or up_max >= 800
    dn_func = any(hmm and ln >= 500 for _, ln, hmm in dn_ncrs) or dn_max >= 800

    t_cnt, _, e_cnt = [int(x) for x in r["trna_T_P_E_counts"].split("/")]
    if up_func and dn_func:
        if (t_cnt >= 2 and e_cnt >= 2) or r["rep_detailed_class"] == "2CR_complete_dup":
            return "GO2_FullBlockDup_GO_FD", "Duplication_Derived"
        return "GO3_DupCR_Sandwich", "Duplication_Derived"

    if up_func and not dn_func:
        if dn_max >= 50:
            return "GO4_RemnantCR2_Rearranged", "Duplication_Derived"
        return "GO5_Transposed_SingleCR_NoRemnant", "Duplication_Derived"

    if not up_func and dn_func:
        if up_max >= 200 or r["rep_detailed_class"] in ("PsiCR_degenerated", "TDRL_intermediate"):
            return "GO4b_RemnantCR1_UpstreamPsiCR", "Duplication_Derived"
        if sum(1 for _, ln, hmm in dn_ncrs if (hmm and ln >= 500) or ln >= 800) >= 2:
            return "GO3_DupCR_Sandwich", "Duplication_Derived"
        return "GO1_Ancestral_SingleCR", "Ancestral_Order"

    return "Other_Incomplete_CR", "Ambiguous"


def check_terminal_overlap(raw_seq: str) -> int:
    s = raw_seq.upper()
    if len(s) < 4000:
        return 0
    head = s[:1500]
    tail = s[-1500:]
    for ov in range(min(1400, len(head)), 79, -1):
        h_pre = head[:ov]
        t_suf = tail[-ov:]
        matches = sum(1 for a, b in zip(h_pre, t_suf) if a == b)
        if matches >= 0.97 * ov:
            return ov
    return 0


def compute_ref_tandem_vntr_masks(seq: str, win_size: int = 100) -> Tuple[np.ndarray, np.ndarray]:
    s = seq.upper()
    L = len(s)
    n_bins = L // win_size
    circ = s + s[:300]
    bin_mask = np.zeros(n_bins, dtype=bool)
    base_mask = np.zeros(L, dtype=bool)
    for b in range(n_bins):
        st = (b * win_size - 80) % L
        sub = circ[st : st + 260] if st + 260 <= len(circ) else (s[st:] + s[: (st + 260) % L])
        k12 = [sub[j : j + 12] for j in range(max(0, len(sub) - 11)) if "N" not in sub[j : j + 12]]
        if len(k12) >= 40 and (len(set(k12)) / float(len(k12))) < 0.55:
            bin_mask[b] = True
            base_mask[b * win_size : (b + 1) * win_size] = True
    return bin_mask, base_mask


def detect_self_duplication_blocks(seq: str, min_len: int = 600, min_ident: float = 0.85) -> List[Tuple[int, int, int, int, float]]:
    s = seq.upper()
    L = len(s)
    if L < 5000:
        return []

    def _kmer_complexity(sub: str) -> float:
        if len(sub) < 30:
            return 0.0
        n_w = len(sub) - 14
        k15 = {sub[j : j + 15] for j in range(n_w) if "N" not in sub[j : j + 15]}
        return len(k15) / float(max(1, n_w))

    try:
        mm2_bin = resolve_binary("minimap2")
        with tempfile.TemporaryDirectory() as td:
            fa = Path(td) / "self_check.fa"
            fa.write_text(f">s\n{s}\n", encoding="utf-8")
            paf = subprocess.check_output(
                [mm2_bin, "-DP", "-r", "80,250", "-k15", "-w5", "-m100", str(fa), str(fa)],
                stderr=subprocess.DEVNULL,
                text=True,
            )
        hits_mm2: List[Tuple[int, int, int, int, float]] = []
        for ln in paf.strip().splitlines():
            f = ln.split("\t")
            if len(f) < 11:
                continue
            qs, qe, st, ts, te, matches, blen = (
                int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[9]), int(f[10])
            )
            if st != "+" or qs >= ts:
                continue
            if ts < qe - 40 or (qs <= 30 and te >= L - 30):
                continue
            span = min(qe - qs, te - ts)
            ident = matches / float(max(1, blen))
            if span >= min_len and ident >= min_ident and _kmer_complexity(s[qs:qe]) >= 0.60:
                hits_mm2.append((qs, qe, ts, te, round(ident, 4)))
        hits_mm2.sort(key=lambda x: -(x[1] - x[0]))
        return hits_mm2
    except Exception:
        return []


_AUDIT_SEQ_CACHE: Dict[Tuple[str, int, str, bool], Tuple[AssemblyAuditResult, str]] = {}
_LANDMARK_V31_CACHE: Dict[Tuple[str, int, str], Tuple[AvianLandmarks, str, bool, bool]] = {}


def audit_mitogenome_sequence(
    rec_id: str,
    raw_seq: str,
    logger=None,
    taxon_order: str = "",
    is_short_read: bool = True,
) -> Tuple[AssemblyAuditResult, str]:
    cache_key = (rec_id, hash(raw_seq), taxon_order, is_short_read)
    if cache_key in _AUDIT_SEQ_CACHE:
        return _AUDIT_SEQ_CACHE[cache_key]

    cache_root, anchors = ensure_cached_anchors()
    cls_dict, rot_seq = annotate_and_classify_record(
        rec_id=rec_id,
        raw_seq=raw_seq,
        evidence_tier="Tier2_ShortRead_or_PCR" if is_short_read else "Tier1_LongRead",
        anchors=anchors,
        work_root=cache_root,
        return_rotated_seq=True,
    )
    mock_row = {
        "window_gene_order": cls_dict["window_gene_order"],
        "nd6_intact_psi": cls_dict["nd6_intact_psi"],
        "trna_T_P_E_counts": cls_dict["trna_T_P_E_counts"],
        "rep_detailed_class": cls_dict["detailed_class"],
    }
    go_code, evo_hist = classify_canonical_5pattern(mock_row)

    term_ov = check_terminal_overlap(raw_seq)
    ncr_lens = [int(x) for x in str(cls_dict.get("ncr_lengths_bp", "")).split(";") if x.strip().isdigit()]
    max_cr_len = max(ncr_lens, default=0)

    L = len(rot_seq)
    blastx_bin = resolve_binary("blastx")
    with tempfile.TemporaryDirectory(dir=str(cache_root)) as td:
        rot_fa = Path(td) / "rot.fa"
        rot_fa.write_text(f">{rec_id}\n{rot_seq}\n", encoding="utf-8")
        pout = run_cmd(
            [
                blastx_bin, "-query", str(rot_fa),
                "-db", str(anchors["prot_db"]), "-evalue", "1e-5", "-seg", "no",
                "-outfmt", "6 qstart qend sseqid bitscore",
            ]
        )
    cyb_ends = []
    nd6_starts = []
    for ln in pout.strip().splitlines():
        qs, qe, sid, _ = ln.split("\t")
        gene = sid.split("__")[0]
        s0, e0 = min(int(qs), int(qe)) - 1, max(int(qs), int(qe))
        if gene == "CYB" and (e0 - s0) >= 600:
            cyb_ends.append(e0)
        elif gene == "ND6" and (e0 - s0) >= 300:
            nd6_starts.append(s0)

    cyb_end = min(cyb_ends) if cyb_ends else max(12000, L - 3000)
    nd6_start = min(nd6_starts) if nd6_starts else min(L - 1500, cyb_end + 140)
    cr_start = max(cyb_end + 200, L - max(900, max_cr_len))

    flags: List[str] = []
    if term_ov >= 80:
        flags.append(f"TERMINAL_CIRCULAR_OVERLAP_ARTIFACT({term_ov}bp)")
    if max_cr_len < 750:
        flags.append(f"SUSPICIOUSLY_TRUNCATED_CR({max_cr_len}bp)")
    if go_code == "GO1_Ancestral_SingleCR" and is_short_read:
        if taxon_order in GO_FD_HIGH_RISK_ORDERS:
            flags.append(f"HIGH_FALSE_NEGATIVE_RISK_SHORTREAD_GO1_IN_{taxon_order.upper()}_RUN_SCAN_READS")
        else:
            flags.append("UNVERIFIED_SHORTREAD_1CR_RECOMMEND_SCAN_READS")

    audit = AssemblyAuditResult(
        record_id=rec_id,
        length_bp=len(raw_seq),
        n_bases=raw_seq.upper().count("N"),
        canonical_gene_order=go_code,
        evolutionary_history=evo_hist,
        detailed_copy_class=cls_dict["detailed_class"],
        window_gene_order=cls_dict["window_gene_order"],
        terminal_self_overlap_bp=term_ov,
        cr_max_length_bp=max_cr_len,
        cyb_end_rotated=cyb_end,
        nd6_start_rotated=nd6_start,
        cr_start_rotated=cr_start,
        qc_flags=flags if flags else ["PASS_NO_ASSEMBLY_RED_FLAGS"],
    )
    _AUDIT_SEQ_CACHE[cache_key] = (audit, rot_seq)
    return audit, rot_seq


def annotate_avian_landmarks_v31(
    rec_id: str,
    raw_seq: str,
    taxon_order: str = "",
    logger=None,
) -> Tuple[AvianLandmarks, str, bool, bool]:
    ck = (rec_id, hash(raw_seq), taxon_order)
    if ck in _LANDMARK_V31_CACHE:
        return _LANDMARK_V31_CACHE[ck]

    audit, rot_seq = audit_mitogenome_sequence(rec_id, raw_seq, logger, taxon_order=taxon_order, is_short_read=True)
    L = len(rot_seq)
    cache_root, anchors = ensure_cached_anchors()

    blastx_bin = resolve_binary("blastx")
    blastn_bin = resolve_binary("blastn")
    with tempfile.TemporaryDirectory(dir=str(cache_root)) as td:
        rot_fa = Path(td) / "rot_lm31.fa"
        rot_fa.write_text(f">{rec_id}\n{rot_seq}\n", encoding="utf-8")
        pout = run_cmd([
            blastx_bin, "-query", str(rot_fa), "-db", str(anchors["prot_db"]),
            "-query_gencode", "2", "-evalue", "1e-5", "-seg", "no", "-outfmt", "6 qstart qend sseqid bitscore",
        ])
        nout = run_cmd([
            blastn_bin, "-task", "blastn", "-word_size", "7", "-evalue", "1e-4", "-dust", "no",
            "-query", str(rot_fa), "-db", str(anchors["nucl_db"]),
            "-outfmt", "6 qstart qend sseqid bitscore length",
        ])

    raw_cyb, raw_nd6 = [], []
    for ln in pout.strip().splitlines():
        qs, qe, sid, bits = ln.split("\t")
        gene = sid.split("__")[0]
        s0, e0 = min(int(qs), int(qe)) - 1, max(int(qs), int(qe))
        if gene == "CYB" and (e0 - s0) >= 140:
            raw_cyb.append((s0, e0, float(bits)))
        elif gene == "ND6" and (e0 - s0) >= 120:
            raw_nd6.append((s0, e0, float(bits)))

    def _chain_pcg_loci(raw_list: List[Tuple[int, int, float]], max_locus_bp: int, min_span_bp: int) -> List[Tuple[float, int, int]]:
        if not raw_list:
            return []
        srt = sorted(raw_list, key=lambda x: (x[0], -x[2]))
        chained: List[List[float]] = []
        for s0, e0, b0 in srt:
            if not chained:
                chained.append([b0, float(s0), float(e0)])
                continue
            prev = chained[-1]
            ps, pe = int(prev[1]), int(prev[2])
            if s0 <= pe + 160 and (max(pe, e0) - ps) <= max_locus_bp:
                if s0 >= pe - 45:
                    prev[0] += b0
                else:
                    prev[0] = max(prev[0], b0)
                prev[2] = float(max(pe, e0))
            else:
                chained.append([b0, float(s0), float(e0)])
        return [(c[0], int(c[1]), int(c[2])) for c in chained if (int(c[2]) - int(c[1])) >= min_span_bp]

    cyb_ivs = _chain_pcg_loci(raw_cyb, max_locus_bp=1350, min_span_bp=500)
    nd6_ivs = _chain_pcg_loci(raw_nd6, max_locus_bp=700, min_span_bp=260)

    trna_ivs: Dict[str, List[Tuple[float, int, int]]] = defaultdict(list)
    for ln in nout.strip().splitlines():
        qs, qe, sid, bits, alen = ln.split("\t")
        feat = sid.split("__")[0]
        if feat in ("trnT", "trnP", "trnE") and int(alen) >= 42:
            s0, e0 = min(int(qs), int(qe)) - 1, max(int(qs), int(qe))
            if s0 >= L // 2:
                trna_ivs[feat].append((float(bits), s0, e0))

    cyb_present = len(cyb_ivs) > 0
    nd6_present = len(nd6_ivs) > 0
    cyb_ivs.sort(reverse=True)
    nd6_ivs.sort(reverse=True)
    cyb_s, cyb_e = (cyb_ivs[0][1], cyb_ivs[0][2]) if cyb_present else (max(11000, L - 4200), audit.cyb_end_rotated)

    def _best_trna(nm: str, lo_bound: int, hi_bound: int, default_s: int) -> Tuple[int, int]:
        cand = sorted(
            [x for x in trna_ivs.get(nm, []) if lo_bound <= x[1] <= hi_bound],
            reverse=True,
        )
        return (cand[0][1], cand[0][2]) if cand else (default_s, min(L, default_s + 70))

    tt_s, tt_e = _best_trna("trnT", cyb_e - 25, cyb_e + 280, min(L, cyb_e + 2))

    if nd6_present:
        max_nd6_bits = nd6_ivs[0][0]
        intact_nd6 = sorted([x for x in nd6_ivs if x[0] >= 0.70 * max_nd6_bits], key=lambda z: z[1])
        nd6_s, nd6_e = intact_nd6[0][1], intact_nd6[0][2]
        nd6_last_e = intact_nd6[-1][2]
        tp_s, tp_e = _best_trna("trnP", tt_s - 15, nd6_s + 50, min(L, max(tt_e + 2, nd6_s - 75)))
        te_s, te_e = _best_trna("trnE", nd6_last_e - 25, nd6_last_e + 180, min(L, nd6_last_e + 2))
        cr_s = min(L, te_e)
    else:
        tp_s, tp_e = tt_e, tt_e
        nd6_s, nd6_e = tt_e, tt_e
        te_s, te_e = tt_e, tt_e
        cr_s = min(L, tt_e + 2)

    cr_e = L
    up_crs: List[Tuple[int, int]] = []
    if nd6_present:
        if (nd6_s - tp_e) >= 450:
            up_crs.append((tp_e, nd6_s))
        elif (tp_s - tt_e) >= 450:
            up_crs.append((tt_e, tp_s))
        if (audit.canonical_gene_order == "GO5_Transposed_SingleCR_NoRemnant" or (L - cr_s) < 250) and up_crs:
            cr_s, cr_e = up_crs[0]

    self_blocks = detect_self_duplication_blocks(rot_seq, min_len=420, min_ident=0.80)
    has_tandem_2cr_self = False
    if not self_blocks and (cr_e - cr_s) >= 2400:
        mm2_bin_lm = resolve_binary("minimap2")
        with tempfile.TemporaryDirectory(dir=str(cache_root)) as td_sd:
            sfa = Path(td_sd) / "self_cr31.fa"
            sfa.write_text(f">s\n{rot_seq}\n", encoding="utf-8")
            paf_sd = subprocess.check_output(
                [mm2_bin_lm, "-DP", "-r", "80,300", "-k15", "-w5", "-m120", str(sfa), str(sfa)],
                stderr=subprocess.DEVNULL,
                text=True,
            )
        _, vbase_lm = compute_ref_tandem_vntr_masks(rot_seq, win_size=100)
        for ln_sd in paf_sd.strip().splitlines():
            fsd = ln_sd.split("\t")
            if len(fsd) < 11:
                continue
            qs, qe, st, ts, te, matches, blen = (
                int(fsd[2]), int(fsd[3]), fsd[4], int(fsd[7]), int(fsd[8]), int(fsd[9]), int(fsd[10])
            )
            if st != "+" or qs >= ts or ts < qe - 40 or (qs <= 30 and te >= L - 30):
                continue
            span_sd = min(qe - qs, te - ts)
            non_vntr_bp = int(np.sum(~vbase_lm[qs:qe]))
            if span_sd >= 500 and non_vntr_bp >= 300 and (matches / max(1, blen)) >= 0.82:
                has_tandem_2cr_self = True
                break

    already_dup = (
        audit.canonical_gene_order in ("GO2_FullBlockDup_GO_FD", "GO3_DupCR_Sandwich")
        or len(self_blocks) >= 1
        or has_tandem_2cr_self
        or audit.detailed_copy_class.startswith("2CR")
    )

    lm = AvianLandmarks(
        L=L,
        cyb_start=cyb_s, cyb_end=cyb_e,
        trnt_start=tt_s, trnt_end=tt_e,
        trnp_start=tp_s, trnp_end=tp_e,
        nd6_start=nd6_s, nd6_end=nd6_e,
        trne_start=te_s, trne_end=te_e,
        cr_start=cr_s, cr_end=cr_e,
        upstream_cr_intervals=up_crs,
        canonical_go=audit.canonical_gene_order,
        window_gene_order=audit.window_gene_order,
        detailed_copy_class=audit.detailed_copy_class,
        already_uncollapsed_2cr=already_dup,
    )
    _LANDMARK_V31_CACHE[ck] = (lm, rot_seq, cyb_present, nd6_present)
    return lm, rot_seq, cyb_present, nd6_present
