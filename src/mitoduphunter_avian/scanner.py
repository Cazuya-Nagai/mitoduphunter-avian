"""Self-contained MitoDupHunter-Avian v3.1.0 structural, coverage, local-graph & ND6-rescue scanner."""
from __future__ import annotations

import bz2
import csv
import gzip
import json
import math
import re
import subprocess
import tempfile
import urllib.parse
import urllib.request
import zlib
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

from .annotator import (
    AvianLandmarks,
    annotate_avian_landmarks_v31,
    compute_ref_tandem_vntr_masks,
)
from .deps import resolve_binary
from .resources import ensure_cached_anchors, get_avian_nd6_bait_kmers, revcomp

__version__ = "3.1.0"

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
IDX_TO_BASE = "ACGT"

ADAPTER_SEEDS = (
    "AGATCGGAAGAGC",
    "GATCGGAAGAGC",
    "ATCGGAAGAGC",
    "CTCTTCCGATCT",
    "AGATCGGAAGAG",
    "CTGTCTCTTATA",
    "TGTCTCTTATAC",
    "AGATGTGTATAAGAGACAG",
    "CTGTCTCTTATACACATCT",
    "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
    "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
)


@dataclass
class SeamCluster:
    junc_type: str
    exit_pos: int
    entry_pos: int
    n_split_reads: int
    n_clip_bridge_reads: int
    n_discordant_pairs: int
    dbg_unitig_supported: bool
    bridge_consensus_seq: str = ""

    @property
    def total_support(self) -> int:
        return self.n_split_reads + self.n_clip_bridge_reads + self.n_discordant_pairs + (2 if self.dbg_unitig_supported else 0)


@dataclass
class AvianScanResultV3:
    sample_id: str
    assembly_id: str
    assembly_length_bp: int
    polished_length_bp: int
    assembly_canonical_go: str
    predicted_true_architecture: str
    reads_processed: int
    mapped_mt_reads: int
    backbone_median_depth: float
    backbone_mov5_cv: float
    backbone_mov5_p99: float
    nd6_raw_mean_depth: float
    cr_raw_mean_depth: float
    cnr_nd6_gc_corrected: float
    cnr_cr_gc_corrected: float
    cnr_full_dup_gc_corrected: float
    cnr_seam_span_gc_corrected: float
    peak_500bp_dup_cnr: float
    n_backjump_split_reads: int
    n_clip_bridge_reads: int
    n_outward_discordant_pairs: int
    n_forward_skip_seams: int
    n_dbg_junction_contigs: int
    n_total_junction_support: int
    top_seam_exit_pos: int
    top_seam_entry_pos: int
    top_seam_type: str
    pseudo_het_sites_dup: int
    pseudo_het_per_kb_dup: float
    pseudo_het_sites_backbone: int
    pseudo_het_per_kb_backbone: float
    reference_snps_polished: int
    reference_indels_polished: int
    verdict: str
    confidence: str
    interpretation: str
    max_100bp_cnr: float = 0.0
    min_seam_threshold_used: int = 2
    low_coverage_hold: bool = False
    is_10x_Or_Wave_Library: bool = False
    qc_warnings: List[str] = field(default_factory=list)
    tool_version: str = __version__


def _open_fastq_text(p: Path):
    s = str(p)
    if s.endswith(".gz"):
        return gzip.open(p, "rt", encoding="latin1", errors="ignore")
    if s.endswith(".bz2"):
        return bz2.open(p, "rt", encoding="latin1", errors="ignore")
    return p.open("r", encoding="latin1", errors="ignore")


def parse_cigar_ops(cigar: str) -> List[Tuple[int, str]]:
    return [(int(m.group(1)), m.group(2)) for m in CIGAR_RE.finditer(cigar)]


def ref_span_from_ops(ops: List[Tuple[int, str]]) -> int:
    return sum(ln for ln, op in ops if op in ("M", "D", "N", "=", "X"))


def count_fastq_reads(fq_path: Path) -> int:
    name = str(fq_path)
    opener = gzip.open if name.endswith(".gz") else (bz2.open if name.endswith(".bz2") else open)
    lines = 0
    with opener(fq_path, "rb") as fh:
        for _ in fh:
            lines += 1
    return lines // 4


def compute_depth_scaled_seam_floor(bb_median: float) -> int:
    return max(2, int(math.ceil(0.045 * max(0.0, bb_median))))


def circular_mov5(clean_bin_cnr: np.ndarray) -> np.ndarray:
    if len(clean_bin_cnr) < 5:
        return clean_bin_cnr.copy()
    wrapped = np.concatenate([clean_bin_cnr, clean_bin_cnr[:4]])
    return np.convolve(wrapped, np.ones(5) / 5.0, mode="valid")


def strip_adapter_from_clip(clip_seq: str, is_5prime: bool) -> str:
    s = clip_seq.upper()
    if len(s) < 16:
        return ""
    if is_5prime:
        best_cut = 0
        for ad in ADAPTER_SEEDS:
            rc_ad = revcomp(ad)
            for pat in (ad, rc_ad):
                idx = s.rfind(pat[:12])
                if idx != -1:
                    best_cut = max(best_cut, idx + len(pat[:12]))
        if best_cut > 0:
            s = s[best_cut:]
    else:
        best_end = len(s)
        for ad in ADAPTER_SEEDS:
            rc_ad = revcomp(ad)
            for pat in (ad, rc_ad):
                idx = s.find(pat[:11])
                if idx != -1:
                    best_end = min(best_end, idx)
        if best_end < len(s):
            s = s[:best_end]
    return s if len(s) >= 16 else ""


def seq_complexity_ok(s: str, min_k4_div: float = 0.28, max_single_base: float = 0.82) -> bool:
    u = s.upper().replace("N", "")
    if len(u) < 16:
        return False
    cnts = Counter(u)
    if max(cnts.values()) / len(u) > max_single_base:
        return False
    if re.search(r"(A{14,}|T{14,}|C{12,}|G{12,})", u):
        stripped = re.sub(r"(A{10,}|T{10,}|C{9,}|G{9,})", "", u)
        if len(stripped) < 18:
            return False
        u_chk = stripped
    else:
        u_chk = u
    if len(u_chk) < 16:
        return False
    k4 = {u_chk[i : i + 4] for i in range(len(u_chk) - 3)}
    if len(k4) >= 12:
        return True
    denom = min(28, max(1, len(u_chk) - 3))
    return (len(k4) / denom) >= min_k4_div and len(k4) >= 7


def subseq_k4_cosine(s1: str, s2: str) -> float:
    a, b = s1.upper(), s2.upper()
    if len(a) < 16 or len(b) < 16:
        return 0.0
    c1 = Counter(a[i : i + 4] for i in range(len(a) - 3) if "N" not in a[i : i + 4])
    c2 = Counter(b[i : i + 4] for i in range(len(b) - 3) if "N" not in b[i : i + 4])
    if not c1 or not c2:
        return 0.0
    keys = set(c1) | set(c2)
    dot = sum(c1[k] * c2[k] for k in keys)
    n1 = math.sqrt(sum(v * v for v in c1.values()))
    n2 = math.sqrt(sum(v * v for v in c2.values()))
    return dot / max(1e-9, n1 * n2)


def detect_10x_gemcode_prefix(r1_path: Path, max_reads: int = 3000) -> int:
    n = 0
    hits = 0
    with _open_fastq_text(r1_path) as fh:
        while n < max_reads:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip().upper()
            fh.readline()
            q = fh.readline()
            if not q:
                break
            n += 1
            if len(s) >= 60 and ("CTTATAT" in s[15:26] or "TTTCTTA" in s[15:25]):
                hits += 1
    if n >= 100 and (hits / n) >= 0.18:
        return 23
    return 0


def prefilter_avian_mt_pairs(
    r1_path: Path,
    r2_path: Optional[Path],
    ref_seq: str,
    anchor_nucl_fa: Path,
    out_dir: Path,
    trim_r1_bp: int = 0,
    k: int = 19,
    step: int = 11,
) -> Tuple[Path, Optional[Path], int]:
    kset = set()
    seqs_to_index = [ref_seq.upper()]
    if anchor_nucl_fa.exists():
        for rec in SeqIO.parse(str(anchor_nucl_fa), "fasta"):
            seqs_to_index.append(str(rec.seq).upper())

    for sq in seqs_to_index:
        circ = sq + sq[: k - 1] if len(sq) > 500 else sq
        for strand_sq in (circ, revcomp(circ)):
            for i in range(0, max(0, len(strand_sq) - k + 1)):
                km = strand_sq[i : i + k]
                if "N" not in km:
                    kset.add(km)

    def _has_mt_seed(s: str) -> bool:
        u = s.upper()
        lim = len(u) - k
        for idx in range(0, lim + 1, step):
            if u[idx : idx + k] in kset:
                return True
        if lim >= 0 and u[lim : lim + k] in kset:
            return True
        return False

    n_total_reads = 0
    r1_out = out_dir / "mt_recruited_R1.fq"
    if r2_path is None:
        with _open_fastq_text(r1_path) as f1, r1_out.open("w", encoding="utf-8") as o1:
            while True:
                h1 = f1.readline()
                if not h1:
                    break
                s1, p1, q1 = f1.readline().rstrip("\r\n"), f1.readline(), f1.readline().rstrip("\r\n")
                if not q1:
                    break
                n_total_reads += 1
                if trim_r1_bp > 0 and len(s1) > trim_r1_bp + 30:
                    s1, q1 = s1[trim_r1_bp:], q1[trim_r1_bp:]
                if _has_mt_seed(s1):
                    o1.write(f"{h1}{s1}\n+\n{q1}\n")
        return r1_out, None, n_total_reads

    r2_out = out_dir / "mt_recruited_R2.fq"
    with _open_fastq_text(r1_path) as f1, _open_fastq_text(r2_path) as f2, r1_out.open("w", encoding="utf-8") as o1, r2_out.open("w", encoding="utf-8") as o2:
        while True:
            h1, h2 = f1.readline(), f2.readline()
            if not h1 or not h2:
                break
            s1, p1, q1 = f1.readline().rstrip("\r\n"), f1.readline(), f1.readline().rstrip("\r\n")
            s2, p2, q2 = f2.readline().rstrip("\r\n"), f2.readline(), f2.readline().rstrip("\r\n")
            if not q1 or not q2:
                break
            n_total_reads += 2
            if trim_r1_bp > 0 and len(s1) > trim_r1_bp + 30:
                s1, q1 = s1[trim_r1_bp:], q1[trim_r1_bp:]
            if _has_mt_seed(s1) or _has_mt_seed(s2):
                o1.write(f"{h1}{s1}\n+\n{q1}\n")
                o2.write(f"{h2}{s2}\n+\n{q2}\n")
    return r1_out, r2_out, n_total_reads


def adapt_avian_reference_to_sample(
    rot_seq: str,
    lm: AvianLandmarks,
    r1_path: Path,
    r2_path: Optional[Path],
    mm2_bin: str,
    threads: int = 4,
) -> Tuple[str, AvianLandmarks, int, int]:
    cur_seq = rot_seq
    tot_snps = 0
    tot_indels = 0

    for p_iter in range(2):
        Lc = len(cur_seq)
        pad = min(1500, Lc // 3)
        padded = cur_seq + cur_seq[:pad]
        with tempfile.TemporaryDirectory() as td:
            fa = Path(td) / "pol_ref.fa"
            fa.write_text(f">r\n{padded}\n", encoding="utf-8")
            cmd = [mm2_bin, "-ax", "sr", "-k11", "-w4", "-Y", "-t", str(max(1, threads)), str(fa), str(r1_path)]
            if r2_path is not None:
                cmd.append(str(r2_path))
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            assert proc.stdout is not None

            bc = np.zeros((Lc, 4), dtype=np.int32)
            cov = np.zeros(Lc, dtype=np.int32)
            ins_votes: Dict[int, Counter] = defaultdict(Counter)
            del_votes: Dict[int, Counter] = defaultdict(Counter)
            clip3_by_pos: Dict[int, List[str]] = defaultdict(list)
            clip5_by_pos: Dict[int, List[str]] = defaultdict(list)

            for ln in proc.stdout:
                if ln.startswith("@"):
                    continue
                f = ln.rstrip("\n").split("\t")
                if len(f) < 11:
                    continue
                flag = int(f[1])
                if flag & 0x904 or f[5] == "*":
                    continue
                ops = parse_cigar_ops(f[5])
                alen = ref_span_from_ops(ops)
                if alen < 28:
                    continue
                nm = 0
                for tg in f[11:]:
                    if tg.startswith("NM:i:"):
                        nm = int(tg[5:])
                        break
                if (1.0 - nm / max(1, alen)) < 0.78:
                    continue
                pos0 = int(f[3]) - 1
                seq = f[9].upper()
                r_i = 0
                g_i = pos0
                for oplen, op in ops:
                    if op in ("M", "=", "X"):
                        for k in range(oplen):
                            gp = (g_i + k) % Lc
                            cov[gp] += 1
                            b_idx = BASE_TO_IDX.get(seq[r_i + k])
                            if b_idx is not None:
                                bc[gp, b_idx] += 1
                        r_i += oplen
                        g_i += oplen
                    elif op == "I":
                        if oplen <= 45:
                            ins_votes[g_i % Lc][seq[r_i : r_i + oplen]] += 1
                        r_i += oplen
                    elif op == "D":
                        if oplen <= 45:
                            del_votes[g_i % Lc][oplen] += 1
                        g_i += oplen
                    elif op == "S":
                        if r_i == 0 and oplen >= 18:
                            cl = strip_adapter_from_clip(seq[:oplen], True)
                            if cl:
                                clip5_by_pos[pos0 % Lc].append(cl)
                        elif r_i + oplen == len(seq) and oplen >= 18:
                            cl = strip_adapter_from_clip(seq[-oplen:], False)
                            if cl:
                                clip3_by_pos[(pos0 + alen) % Lc].append(cl)
                        r_i += oplen
                    elif op == "N":
                        g_i += oplen
            proc.wait()

        if float(np.median(cov[: max(2000, Lc - 4000)])) < 6.0:
            break

        gap_replacements: Dict[int, Tuple[int, str]] = {}
        if p_iter == 0:
            in_z, zs = False, 0
            for idx_b in range(max(0, lm.cyb_start - 200), Lc):
                if cov[idx_b] <= 1 and not in_z:
                    in_z, zs = True, idx_b
                elif cov[idx_b] > 1 and in_z:
                    ze = idx_b
                    in_z = False
                    if 10 <= (ze - zs) <= 220:
                        l_clips = [s for p in range(max(0, zs - 15), min(Lc, zs + 6)) for s in clip3_by_pos.get(p, [])]
                        r_clips = [s for p in range(max(0, ze - 5), min(Lc, ze + 16)) for s in clip5_by_pos.get(p, [])]
                        if l_clips and r_clips:
                            l_rep = max(l_clips, key=len)
                            r_rep = max(r_clips, key=len)
                            for ov in range(min(45, len(l_rep), len(r_rep)), 13, -1):
                                if l_rep[-ov:] == r_rep[:ov]:
                                    bridged = l_rep + r_rep[ov:]
                                    if len(bridged) <= 350:
                                        gap_replacements[zs] = (ze, bridged)
                                    break

        out_chars: List[str] = []
        new_map = np.zeros(Lc + 1, dtype=np.int32)
        idx = 0
        n_snp_round = 0
        n_indel_round = 0
        while idx < Lc:
            new_map[idx] = len(out_chars)
            if idx in gap_replacements:
                ze, br_seq = gap_replacements[idx]
                out_chars.append(br_seq)
                for k_f in range(idx + 1, min(Lc + 1, ze)):
                    new_map[k_f] = len(out_chars)
                idx = ze
                n_indel_round += 1
                continue

            if idx in ins_votes and cov[idx] >= 5:
                top_ins, ins_cnt = ins_votes[idx].most_common(1)[0]
                if ins_cnt >= max(3, int(0.55 * cov[idx])):
                    out_chars.append(top_ins)
                    n_indel_round += 1

            if idx in del_votes and cov[max(0, idx - 1)] >= 5:
                top_del_len, del_cnt = del_votes[idx].most_common(1)[0]
                if del_cnt >= max(3, int(0.55 * cov[max(0, idx - 1)])) and idx + top_del_len <= Lc:
                    for k_d in range(idx, idx + top_del_len):
                        new_map[k_d] = len(out_chars)
                    idx += top_del_len
                    n_indel_round += 1
                    continue

            tot_b = int(np.sum(bc[idx]))
            ref_b = cur_seq[idx]
            if tot_b >= 4:
                best_bi = int(np.argmax(bc[idx]))
                best_cnt = int(bc[idx, best_bi])
                cand_b = IDX_TO_BASE[best_bi]
                if cand_b != ref_b and (best_cnt / tot_b) >= 0.72:
                    out_chars.append(cand_b)
                    n_snp_round += 1
                else:
                    out_chars.append(ref_b)
            else:
                out_chars.append(ref_b)
            idx += 1

        new_map[Lc] = len(out_chars)
        next_seq = "".join(out_chars)
        tot_snps += n_snp_round
        tot_indels += n_indel_round

        def _tr(p: int) -> int:
            return int(new_map[min(Lc, max(0, p))])

        lm = AvianLandmarks(
            L=len(next_seq),
            cyb_start=_tr(lm.cyb_start), cyb_end=_tr(lm.cyb_end),
            trnt_start=_tr(lm.trnt_start), trnt_end=_tr(lm.trnt_end),
            trnp_start=_tr(lm.trnp_start), trnp_end=_tr(lm.trnp_end),
            nd6_start=_tr(lm.nd6_start), nd6_end=_tr(lm.nd6_end),
            trne_start=_tr(lm.trne_start), trne_end=_tr(lm.trne_end),
            cr_start=_tr(lm.cr_start), cr_end=len(next_seq),
            upstream_cr_intervals=[(_tr(a), _tr(b)) for a, b in lm.upstream_cr_intervals],
            canonical_go=lm.canonical_go,
            window_gene_order=lm.window_gene_order,
            detailed_copy_class=lm.detailed_copy_class,
            already_uncollapsed_2cr=lm.already_uncollapsed_2cr,
        )
        cur_seq = next_seq
        if n_snp_round == 0 and n_indel_round == 0:
            break

    return cur_seq, lm, tot_snps, tot_indels


def classify_avian_seam_coordinates(bp_exit: int, bp_entry: int, lm: AvianLandmarks) -> str:
    L = lm.L
    if bp_exit >= L - 45 and bp_entry <= 45:
        return ""
    cdist = min((bp_exit - bp_entry) % L, (bp_entry - bp_exit) % L)
    if cdist < 260:
        return ""

    if bp_exit >= (lm.nd6_start + 100) and (lm.cyb_start - 150) <= bp_entry <= (lm.cr_start + 140):
        if (bp_exit - bp_entry) >= 420:
            return "BACKJUMP_BLOCK"

    if bp_exit >= (lm.cr_start + 260) and (lm.cr_start - 80) <= bp_entry < (bp_exit - 320):
        return "BACKJUMP_CR"

    if (lm.cyb_end - 45) <= bp_exit <= (lm.nd6_start + 45) and (lm.cr_start - 65) <= bp_entry <= min(L, lm.cr_start + 260):
        if (bp_entry - bp_exit) >= 380:
            return "FWD_SKIP_SANDWICH"

    if lm.upstream_cr_intervals:
        u_s, u_e = lm.upstream_cr_intervals[0]
        if bp_exit >= (lm.nd6_end - 40) and (u_s - 60) <= bp_entry <= (u_e - 100) and (bp_exit - bp_entry) >= 400:
            return "TRANSPOSED_CR_SEAM"

    return ""


def find_clip_bridge_overlap(clip3_cons: str, clip5_cons: str) -> str:
    if not (seq_complexity_ok(clip3_cons) and seq_complexity_ok(clip5_cons)):
        return ""
    k = 15
    seeds: Dict[str, List[int]] = defaultdict(list)
    for i in range(len(clip3_cons) - k + 1):
        km = clip3_cons[i : i + k]
        if "N" not in km and len(set(km)) >= 3:
            seeds[km].append(i)
    best_bridge = ""
    for j in range(len(clip5_cons) - k + 1):
        km = clip5_cons[j : j + k]
        if km not in seeds:
            continue
        for i in seeds[km]:
            lo3, lo5 = i, j
            hi3, hi5 = i + k, j + k
            mism = 0
            while lo3 > 0 and lo5 > 0:
                if clip3_cons[lo3 - 1] != clip5_cons[lo5 - 1]:
                    if (mism + 1) / (hi3 - lo3 + 1) > 0.12:
                        break
                    mism += 1
                lo3 -= 1
                lo5 -= 1
            while hi3 < len(clip3_cons) and hi5 < len(clip5_cons):
                if clip3_cons[hi3] != clip5_cons[hi5]:
                    if (mism + 1) / (hi3 - lo3 + 1) > 0.12:
                        break
                    mism += 1
                hi3 += 1
                hi5 += 1
            ov_len = hi3 - lo3
            if ov_len >= 20 and ov_len > len(best_bridge):
                sub3 = clip3_cons[lo3:hi3]
                sub5 = clip5_cons[lo5:hi5]
                matches = sum(1 for a, b in zip(sub3, sub5) if a == b)
                if (matches / ov_len) >= 0.88 and seq_complexity_ok(sub3):
                    best_bridge = sub3
    return best_bridge


def assemble_local_cassette_dbg_contigs(
    reads_seq: List[str],
    polished_seq: str,
    lm: AvianLandmarks,
    bb_median: float,
    mm2_bin: str,
    vntr_base_mask: np.ndarray,
) -> List[Tuple[str, int, int, str]]:
    if len(reads_seq) < 40 or bb_median < 8.0:
        return []
    k = 31
    kcounts: Counter = Counter()
    for s in reads_seq:
        u = s.upper()
        if len(u) < k + 8:
            continue
        for st_u in (u, revcomp(u)):
            for i in range(len(st_u) - k + 1):
                km = st_u[i : i + k]
                if "N" not in km:
                    kcounts[km] += 1

    min_kc = max(2, int(0.10 * bb_median))
    solid = {km for km, c in kcounts.items() if c >= min_kc}
    if len(solid) < 50:
        return []

    def _succ(km: str) -> List[str]:
        pre = km[1:]
        return [pre + b for b in "ACGT" if (pre + b) in solid]

    def _pred(km: str) -> List[str]:
        suf = km[:-1]
        return [b + suf for b in "ACGT" if (b + suf) in solid]

    visited = set()
    unitigs: List[str] = []
    starts = [km for km in solid if len(_pred(km)) != 1 or len(_succ(km)) != 1]
    for st_km in starts:
        for nxt in _succ(st_km):
            edge = (st_km, nxt)
            if edge in visited:
                continue
            visited.add(edge)
            chars = [st_km, nxt[-1]]
            cur = nxt
            steps = 0
            while steps < 3500:
                steps += 1
                if len(_pred(cur)) != 1:
                    break
                sc = _succ(cur)
                if len(sc) != 1:
                    break
                nx2 = sc[0]
                if (cur, nx2) in visited:
                    break
                visited.add((cur, nx2))
                chars.append(nx2[-1])
                cur = nx2
            utg = "".join(chars)
            if len(utg) >= 130 and seq_complexity_ok(utg):
                unitigs.append(utg)

    if not unitigs:
        return []

    L = len(polished_seq)
    padded = polished_seq + polished_seq[: min(1400, L // 3)]
    verified_juncs: List[Tuple[str, int, int, str]] = []
    seen_pairs = set()

    with tempfile.TemporaryDirectory() as td:
        ref_fa = Path(td) / "ref.fa"
        utg_fa = Path(td) / "utg.fa"
        ref_fa.write_text(f">ref\n{padded}\n", encoding="utf-8")
        utg_fa.write_text("\n".join(f">u{i}\n{s}" for i, s in enumerate(unitigs[:800])) + "\n", encoding="utf-8")
        paf = subprocess.check_output(
            [mm2_bin, "-cx", "sr", "-k15", "-w5", "--secondary=no", str(ref_fa), str(utg_fa)],
            stderr=subprocess.DEVNULL,
            text=True,
        )

    by_u: Dict[str, List[Tuple[int, int, str, int, int]]] = defaultdict(list)
    for ln in paf.strip().splitlines():
        f = ln.split("\t")
        if len(f) < 11:
            continue
        uid, qs, qe, st, ts, te, matches, blen = (
            f[0], int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        )
        if blen >= 40 and (matches / max(1, blen)) >= 0.88:
            by_u[uid].append((qs, qe, st, ts, te))

    for uid, segs in by_u.items():
        if len(segs) < 2:
            continue
        segs.sort(key=lambda x: x[0])
        u_idx = int(uid[1:])
        useq = unitigs[u_idx]
        for i in range(len(segs) - 1):
            qs1, qe1, st1, ts1, te1 = segs[i]
            qs2, qe2, st2, ts2, te2 = segs[i + 1]
            if st1 != st2 or abs(qs2 - qe1) > 120:
                continue
            if st1 == "+":
                bp_exit, bp_entry = te1 % L, ts2 % L
            else:
                bp_exit, bp_entry = te2 % L, ts1 % L
            if vntr_base_mask[bp_exit] and vntr_base_mask[bp_entry]:
                continue
            jtype = classify_avian_seam_coordinates(bp_exit, bp_entry, lm)
            if jtype:
                key = (round(bp_exit / 40), round(bp_entry / 40), jtype)
                if key not in seen_pairs:
                    seen_pairs.add(key)
                    verified_juncs.append((useq, bp_exit, bp_entry, jtype))
    return verified_juncs


def _decompress_partial_gzip(raw_bytes: bytes) -> str:
    """Pure-Python multi-member gzip prefix decompressor (handles byte-range truncated `.fastq.gz` cleanly)."""
    buf = memoryview(raw_bytes)
    pos = 0
    chunks: List[bytes] = []
    while pos < len(buf):
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            chunks.append(decomp.decompress(buf[pos:]))
        except zlib.error:
            break
        if decomp.unused_data:
            pos = len(buf) - len(decomp.unused_data)
        else:
            break
    return b"".join(chunks).decode("latin1", errors="ignore")


def _extract_valid_fastq_quads(raw_bytes: bytes, max_records: int) -> List[Tuple[str, str, str, str]]:
    text = _decompress_partial_gzip(raw_bytes)
    lines = text.splitlines()
    recs: List[Tuple[str, str, str, str]] = []
    n4 = min(max_records * 4, (len(lines) // 4) * 4)
    for i in range(0, n4, 4):
        h, s, p, q = lines[i], lines[i + 1], lines[i + 2], lines[i + 3]
        if h.startswith("@") and p.startswith("+") and len(s) == len(q) and len(s) >= 20:
            recs.append((h, s, p, q))
        else:
            break
    return recs


def stream_ena_fastq_subset(ena_run: str, max_pairs: int, out_dir: Path, logger, target_mb: int = 25) -> Tuple[Path, Optional[Path]]:
    params = urllib.parse.urlencode(
        {
            "result": "read_run",
            "query": f'run_accession="{ena_run}"',
            "fields": "run_accession,study_accession,experiment_accession,fastq_ftp",
            "format": "json",
        }
    )
    url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": f"MitoDupHunter-Avian/{__version__}"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        hits = json.loads(resp.read().decode("utf-8"))
    if not hits or not hits[0].get("fastq_ftp"):
        raise RuntimeError(f"No fastq_ftp links found on EBI ENA for {ena_run}")

    ftps = [u.strip() for u in hits[0]["fastq_ftp"].split(";") if u.strip()]
    paired_1 = [u for u in ftps if u.endswith("_1.fastq.gz")]
    paired_2 = [u for u in ftps if u.endswith("_2.fastq.gz")]
    urls = (
        ["http://" + paired_1[0].lstrip("/"), "http://" + paired_2[0].lstrip("/")]
        if (paired_1 and paired_2)
        else ["http://" + ftps[0].lstrip("/")]
    )

    target_bytes = max(8, target_mb) * 1_000_000
    rec_lists: List[List[Tuple[str, str, str, str]]] = []
    curl_bin = None
    try:
        curl_bin = resolve_binary("curl")
    except FileNotFoundError:
        curl_bin = None

    for idx, http_u in enumerate(urls, start=1):
        raw_b = b""
        for att in range(1, 4):
            if curl_bin:
                tmp_f = out_dir / f"{ena_run}_{idx}_att{att}.part"
                cmd = [
                    curl_bin, "-sSL", "--connect-timeout", "15",
                    "--speed-limit", "5000", "--speed-time", "25",
                    "--max-time", "80", "-r", f"0-{target_bytes - 1}",
                    "-o", str(tmp_f), http_u,
                ]
                subprocess.run(cmd, check=False)
                cur_b = tmp_f.read_bytes() if tmp_f.exists() else b""
                if tmp_f.exists():
                    tmp_f.unlink()
            else:
                r_req = urllib.request.Request(
                    http_u,
                    headers={"Range": f"bytes=0-{target_bytes - 1}", "User-Agent": f"MitoDupHunter-Avian/{__version__}"},
                )
                with urllib.request.urlopen(r_req, timeout=60) as r_resp:
                    cur_b = r_resp.read(target_bytes)
            if len(cur_b) > len(raw_b):
                raw_b = cur_b
            if len(raw_b) >= 6_000_000:
                break
        recs = _extract_valid_fastq_quads(raw_b, max_pairs)
        if logger:
            logger.info("Streamed %.1f MB -> %d valid reads from %s", len(raw_b) / 1e6, len(recs), http_u)
        rec_lists.append(recs)

    if len(rec_lists) == 2:
        n_sync = min(len(rec_lists[0]), len(rec_lists[1]))
        if n_sync < 5000:
            raise RuntimeError(f"Too few synchronized paired reads ({n_sync}) streamed from {ena_run}")
        r1_out = out_dir / f"{ena_run}_1.fastq"
        r2_out = out_dir / f"{ena_run}_2.fastq"
        r1_out.write_text("\n".join(f"{h}\n{s}\n{p}\n{q}" for h, s, p, q in rec_lists[0][:n_sync]) + "\n", encoding="utf-8")
        r2_out.write_text("\n".join(f"{h}\n{s}\n{p}\n{q}" for h, s, p, q in rec_lists[1][:n_sync]) + "\n", encoding="utf-8")
        return r1_out, r2_out

    if len(rec_lists[0]) < 5000:
        raise RuntimeError(f"Too few single-end reads ({len(rec_lists[0])}) streamed from {ena_run}")
    r1_out = out_dir / f"{ena_run}_1.fastq"
    r1_out.write_text("\n".join(f"{h}\n{s}\n{p}\n{q}" for h, s, p, q in rec_lists[0]) + "\n", encoding="utf-8")
    return r1_out, None


def _plot_avian_v3_diagnostic(
    res: AvianScanResultV3,
    bin_mids: np.ndarray,
    bin_cnr: np.ndarray,
    clean_bin_cnr: np.ndarray,
    vntr_mask: np.ndarray,
    het_pos: np.ndarray,
    het_afs: np.ndarray,
    lm: AvianLandmarks,
    clusters: List[SeamCluster],
    out_png: Path,
) -> None:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11.2, 6.2), sharex=True, gridspec_kw={"height_ratios": [2.25, 1.1]})

    for ax in (ax1, ax2):
        ax.axvspan(lm.cyb_start / 1000.0, lm.cyb_end / 1000.0, color="#009E73", alpha=0.12, label="CYB")
        ax.axvspan(lm.cyb_end / 1000.0, lm.cr_start / 1000.0, color="#E69F00", alpha=0.18, label="trnT–P–ND6–E")
        ax.axvspan(lm.cr_start / 1000.0, lm.cr_end / 1000.0, color="#0072B2", alpha=0.15, label="Control Region (CR)")

    mov5 = circular_mov5(clean_bin_cnr)
    is_pos = "COLLAPSED" in res.verdict or "SUSPECT" in res.verdict
    color_line = "#D55E00" if is_pos else "#0072B2"
    y_cap = max(3.0, min(4.8, float(np.percentile(bin_cnr, 98)) * 1.15)) if len(bin_cnr) > 0 else 3.0
    ax1.plot(bin_mids / 1000.0, np.minimum(bin_cnr, y_cap - 0.08), color=color_line, lw=0.95, alpha=0.35, label="100-bp bin CNR")
    ax1.plot(bin_mids / 1000.0, mov5, color=color_line, lw=2.0, label="500-bp circular CNR")
    if np.any(vntr_mask):
        ax1.scatter((bin_mids[vntr_mask]) / 1000.0, np.full(int(np.sum(vntr_mask)), y_cap - 0.12), marker="^", s=26, color="#475569", label="VNTR masked")
    for sc in clusters[:2]:
        ax1.axvline(sc.entry_pos / 1000.0, color="#B91C1C", ls="-.", lw=1.3, alpha=0.8)
        ax1.axvline(sc.exit_pos / 1000.0, color="#B91C1C", ls="-.", lw=1.3, alpha=0.8)
    ax1.axhline(1.0, color="grey", ls="--", lw=1.0, label="1.0x Single-Copy")
    ax1.axhline(2.0, color="#D55E00", ls=":", lw=1.2, label="2.0x Duplicated")
    ax1.set_ylim(0, y_cap)
    ax1.set_ylabel("GC-Normalized Copy Number")
    ax1.set_title(
        f"MitoDupHunter-Avian v{__version__}: {res.sample_id} ({res.assembly_id}) -> {res.verdict} [{res.predicted_true_architecture}]\n"
        f"Depth={res.backbone_median_depth:.1f}x (CV={res.backbone_mov5_cv:.2f}) | ND6={res.cnr_nd6_gc_corrected:.2f}x | "
        f"CR={res.cnr_cr_gc_corrected:.2f}x | Seams={res.n_total_junction_support} "
        f"(split={res.n_backjump_split_reads}, bridge={res.n_clip_bridge_reads}, pair={res.n_outward_discordant_pairs}, DBG={res.n_dbg_junction_contigs})",
        fontsize=9.1,
        fontweight="bold",
    )
    ax1.legend(loc="upper left", fontsize=7.5, ncol=4)
    ax1.grid(alpha=0.25)

    if len(het_pos) > 0:
        ax2.vlines(het_pos / 1000.0, 0, het_afs, color="#CC79A7", lw=1.4)
        ax2.scatter(het_pos / 1000.0, het_afs, color="#CC79A7", s=18, zorder=3, label="Paralogous Pseudo-Het (0.20–0.80 AF)")
        ax2.legend(loc="upper left", fontsize=7.8)
    ax2.axhline(0.5, color="grey", ls=":", lw=0.9)
    ax2.set_ylim(0, 0.85)
    ax2.set_ylabel("Minor Allele Frac.")
    ax2.set_xlabel("Avian trnF-Rotated Mitogenome Coordinate (kb)")
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(str(out_png), dpi=240)
    plt.close(fig)


def scan_avian_mitogenome_v31(
    sample_id: str,
    assembly_fasta: Path,
    r1_path: Path,
    r2_path: Optional[Path],
    out_dir: Path,
    logger=None,
    taxon_order: str = "",
    threads: int = 4,
    min_depth: float = 10.0,
    prefilter_wgs: bool = False,
) -> AvianScanResultV3:
    """Execute the Production-Hardened MitoDupHunter-Avian v3.1.0 scan (100% parity with frozen v3.1.0)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    rec = next(SeqIO.parse(str(assembly_fasta), "fasta"))
    raw_seq = str(rec.seq).upper()

    lm0, rot_seq0, cyb_present, nd6_present = annotate_avian_landmarks_v31(rec.id, raw_seq, taxon_order, logger)
    raw_L = len(rot_seq0)
    is_truncated_partial = (
        (raw_L < 15800)
        or (not cyb_present)
        or ((lm0.cr_end - lm0.cr_start) < 280 and not lm0.upstream_cr_intervals and raw_L < 16300)
    )

    trim_10x_bp = detect_10x_gemcode_prefix(r1_path)
    _, anchors = ensure_cached_anchors()
    mm2_bin = resolve_binary("minimap2")

    warnings: List[str] = []
    if trim_10x_bp > 0:
        warnings.append(f"GEMCODE_10X_R1_PREFIX_TRIMMED({trim_10x_bp}bp)")
    if not nd6_present:
        warnings.append("FASTA_MISSING_ND6_POSSIBLE_GO3_LOOPOUT")
    if is_truncated_partial:
        warnings.append(f"TRUNCATED_OR_PARTIAL_ASSEMBLY(len={raw_L}bp)")

    nd6_baits = get_avian_nd6_bait_kmers(k=17) if not nd6_present else set()
    nd6_unmapped_read_hits = 0

    with tempfile.TemporaryDirectory() as td_work_s:
        td_work = Path(td_work_s)
        if prefilter_wgs or trim_10x_bp > 0:
            use_r1, use_r2, n_input_reads = prefilter_avian_mt_pairs(
                r1_path, r2_path, rot_seq0, anchors["nucl_fa"], td_work, trim_r1_bp=trim_10x_bp
            )
        else:
            use_r1, use_r2 = r1_path, r2_path
            n_input_reads = count_fastq_reads(r1_path) * (2 if r2_path else 1)

        if lm0.already_uncollapsed_2cr:
            pol_seq, lm, n_pol_snps, n_pol_indels = rot_seq0, lm0, 0, 0
        else:
            pol_seq, lm, n_pol_snps, n_pol_indels = adapt_avian_reference_to_sample(
                rot_seq0, lm0, use_r1, use_r2, mm2_bin, threads=threads
            )
            if n_pol_snps + n_pol_indels > 0:
                warnings.append(f"CROSS_INDIV_REF_ADAPTED(snps={n_pol_snps},indels={n_pol_indels})")

        L = lm.L
        pad_bp = min(1500, L // 3)
        padded_seq = pol_seq + pol_seq[:pad_bp]
        ref_vntr_bin_mask, ref_vntr_base_mask = compute_ref_tandem_vntr_masks(pol_seq, win_size=100)

        padded_fa = td_work / "adapted_padded31.fa"
        padded_fa.write_text(f">mt_avian_v31\n{padded_seq}\n", encoding="utf-8")
        cmd = [mm2_bin, "-ax", "sr", "-k11", "-w4", "-Y", "-t", str(max(1, threads)), str(padded_fa), str(use_r1)]
        if use_r2 is not None:
            cmd.append(str(use_r2))

        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        assert proc.stdout is not None

        cov = np.zeros(L, dtype=np.int32)
        base_counts = np.zeros((L, 4), dtype=np.int32)
        mapped_mt_reads = 0
        raw_splits: List[Tuple[int, int, str, str]] = []
        pair_aln: Dict[str, List[Tuple[bool, int, int, int]]] = defaultdict(list)
        clip3_raw: Dict[int, List[Tuple[str, str, bool]]] = defaultdict(list)
        clip5_raw: Dict[int, List[Tuple[str, str, bool]]] = defaultdict(list)
        cassette_qnames = set()
        all_reads_by_q: Dict[str, List[str]] = defaultdict(list)

        cassette_lo = max(0, lm.cyb_start - 300)

        for line in proc.stdout:
            if line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            qname = parts[0]
            flag = int(parts[1])
            is_r1 = bool(flag & 0x40)
            seq = parts[9].upper()
            qual = parts[10]

            if not (flag & 0x900) and len(all_reads_by_q) < 60000:
                all_reads_by_q[qname].append(seq)

            if flag & 0x4 or parts[5] == "*":
                if nd6_baits and len(seq) >= 60:
                    hits_k = 0
                    for idx_k in range(0, len(seq) - 17, 9):
                        if seq[idx_k : idx_k + 17] in nd6_baits:
                            hits_k += 1
                            if hits_k >= 2:
                                nd6_unmapped_read_hits += 1
                                break
                continue
            if flag & 0x900:
                continue

            ops = parse_cigar_ops(parts[5])
            alen = ref_span_from_ops(ops)
            nm = 0
            sa_tag = ""
            for tg in parts[11:]:
                if tg.startswith("NM:i:"):
                    nm = int(tg[5:])
                elif tg.startswith("SA:Z:"):
                    sa_tag = tg[5:]

            if alen < 26:
                continue
            ident = 1.0 - (nm / max(1, alen))
            if ident < 0.82:
                continue

            pos0 = int(parts[3]) - 1
            strand = -1 if (flag & 0x10) else 1
            mapped_mt_reads += 1

            if (pos0 % L) >= cassette_lo or ((pos0 + alen) % L) >= cassette_lo:
                cassette_qnames.add(qname)

            if flag & 0x1:
                pair_aln[qname].append((is_r1, strand, pos0, pos0 + alen))

            if alen >= 38:
                r_idx = 0
                g_idx = pos0
                use_qual = len(qual) == len(seq)
                for oplen, op in ops:
                    if op in ("M", "=", "X"):
                        for k in range(oplen):
                            gp = (g_idx + k) % L
                            cov[gp] += 1
                            if not use_qual or (ord(qual[r_idx + k]) - 33) >= 20:
                                b_i = BASE_TO_IDX.get(seq[r_idx + k])
                                if b_i is not None:
                                    base_counts[gp, b_i] += 1
                        r_idx += oplen
                        g_idx += oplen
                    elif op in ("I", "S"):
                        r_idx += oplen
                    elif op in ("D", "N"):
                        g_idx += oplen

            if ops[0][1] == "S" and ops[0][0] >= 18 and alen >= 30:
                cl5 = strip_adapter_from_clip(seq[: ops[0][0]], True)
                if cl5:
                    clip5_raw[pos0 % L].append((cl5, qname, is_r1))
            if ops[-1][1] == "S" and ops[-1][0] >= 18 and alen >= 30:
                cl3 = strip_adapter_from_clip(seq[-ops[-1][0] :], False)
                if cl3:
                    clip3_raw[(pos0 + alen) % L].append((cl3, qname, is_r1))

            if sa_tag and alen >= 26:
                lead1 = ops[0][0] if ops[0][1] in ("S", "H") else 0
                qspan1 = sum(n for n, o in ops if o in ("M", "I", "=", "X"))
                sub1 = seq[lead1 : lead1 + qspan1]
                for sa_entry in sa_tag.strip(";").split(";"):
                    if not sa_entry:
                        continue
                    sf = sa_entry.split(",")
                    if len(sf) < 6:
                        continue
                    sa_pos0 = int(sf[1]) - 1
                    sa_str = 1 if sf[2] == "+" else -1
                    if sa_str != strand:
                        continue
                    sa_ops = parse_cigar_ops(sf[3])
                    sa_alen = ref_span_from_ops(sa_ops)
                    if sa_alen < 22:
                        continue
                    lead2 = sa_ops[0][0] if sa_ops[0][1] in ("S", "H") else 0
                    qspan2 = sum(n for n, o in sa_ops if o in ("M", "I", "=", "X"))
                    sub2 = seq[lead2 : lead2 + qspan2]
                    if lead1 <= lead2:
                        bp_exit, bp_entry = (pos0 + alen) % L, sa_pos0 % L
                        s_ex, s_en = sub1, sub2
                    else:
                        bp_exit, bp_entry = (sa_pos0 + sa_alen) % L, pos0 % L
                        s_ex, s_en = sub2, sub1
                    raw_splits.append((bp_exit, bp_entry, s_ex, s_en))
                    break
        proc.wait()

        win_size = 100
        n_bins = L // win_size
        bin_starts = np.arange(n_bins) * win_size
        bin_mids = bin_starts + win_size // 2
        bin_gc = np.array(
            [(pol_seq[s : s + win_size].count("G") + pol_seq[s : s + win_size].count("C")) / win_size for s in bin_starts]
        )
        bin_raw_depth = np.array([float(np.mean(cov[s : s + win_size])) for s in bin_starts])

        bb_start = 150
        bb_end = max(3000, lm.cyb_start - 150)
        pcg_bb_start = min(2650, bb_end - 1500)
        bb_mask = (bin_mids >= bb_start) & (bin_mids < bb_end)
        pcg_bb_mask = (bin_mids >= pcg_bb_start) & (bin_mids < bb_end)

        bb_depths = bin_raw_depth[bb_mask]
        bb_gcs = bin_gc[bb_mask]
        bb_median = float(np.median(bb_depths)) if len(bb_depths) > 0 else 0.0

        if bb_median >= 5.0 and len(bb_depths) >= 20:
            q15, q85 = np.percentile(bb_depths, [15, 85])
            trim = (bb_depths >= q15) & (bb_depths <= q85)
            if np.sum(trim) >= 10 and np.std(bb_gcs[trim]) > 0.02:
                slope, _ = np.polyfit(bb_gcs[trim], bb_depths[trim], 1)
                raw_exp = bb_median + 0.5 * slope * (bin_gc - float(np.median(bb_gcs[trim])))
                expected_depth = np.clip(raw_exp, 0.75 * bb_median, 1.25 * bb_median)
            else:
                expected_depth = np.full_like(bin_raw_depth, bb_median)
            bin_cnr = bin_raw_depth / np.maximum(1.0, expected_depth)
        else:
            bin_cnr = bin_raw_depth / max(1.0, bb_median)

        max_bin_cnr = float(np.max(bin_cnr)) if len(bin_cnr) > 0 else 0.0
        vntr_spike_mask = (bin_cnr > 4.0) | ref_vntr_bin_mask
        clean_bin_cnr = np.where(vntr_spike_mask, 1.0, np.minimum(2.6, bin_cnr))

        vntr_base_mask = ref_vntr_base_mask.copy()
        for bi, is_v in enumerate(vntr_spike_mask):
            if is_v:
                vntr_base_mask[bi * win_size : (bi + 1) * win_size] = True
        if np.any(vntr_spike_mask):
            warnings.append(f"VNTR_MINISATELLITE_SPIKE_MASKED(max={max_bin_cnr:.1f}x)")

        pcg_bb_cnr = clean_bin_cnr[pcg_bb_mask]
        if len(pcg_bb_cnr) >= 8:
            bb_mov5 = np.convolve(pcg_bb_cnr, np.ones(5) / 5.0, mode="valid")
            bb_cv = float(np.std(bb_mov5))
            bb_p99 = float(np.percentile(bb_mov5, 99))
        else:
            bb_cv, bb_p99 = 0.12, 1.30

        is_wave_lib = (trim_10x_bp > 0) or (bb_cv >= 0.22) or (bb_p99 >= 1.50)
        if is_wave_lib:
            warnings.append(f"AMPLIFICATION_WAVE_OR_10X_DETECTED(bb_cv={bb_cv:.2f},bb_p99={bb_p99:.2f}x)")

        seam_bins: Dict[Tuple[str, int, int], Dict[str, Any]] = defaultdict(
            lambda: {"splits": 0, "clip_bridge": 0, "discord": 0, "dbg": False, "ex_pts": [], "en_pts": [], "bridge_seq": ""}
        )

        def _bin_key(jt: str, ex: int, en: int) -> Tuple[str, int, int]:
            for (k_jt, k_ex, k_en) in seam_bins.keys():
                if k_jt == jt and abs(ex - k_ex) <= 260 and abs(en - k_en) <= 260:
                    return (k_jt, k_ex, k_en)
            return (jt, int(round(ex / 50.0) * 50), int(round(en / 50.0) * 50))

        for bp_ex, bp_en, s_ex, s_en in raw_splits:
            jtype = classify_avian_seam_coordinates(bp_ex, bp_en, lm)
            if not jtype:
                continue
            if vntr_base_mask[bp_ex] and vntr_base_mask[bp_en]:
                continue
            if jtype == "BACKJUMP_CR":
                if (vntr_base_mask[bp_ex] or vntr_base_mask[bp_en]) and (bp_ex - bp_en) < 480:
                    continue
                if subseq_k4_cosine(s_ex, s_en) >= 0.80:
                    continue
                if not (seq_complexity_ok(s_ex) and seq_complexity_ok(s_en)):
                    continue
            else:
                if not (seq_complexity_ok(s_ex) or seq_complexity_ok(s_en)):
                    continue
            bk = _bin_key(jtype, bp_ex, bp_en)
            seam_bins[bk]["splits"] += 1
            seam_bins[bk]["ex_pts"].append(bp_ex)
            seam_bins[bk]["en_pts"].append(bp_en)

        inward_spans: List[int] = []
        bg_discord_count = 0
        cand_discord_obs: List[Tuple[str, int, int]] = []
        mate_index_by_q = pair_aln

        for qname, mlist in pair_aln.items():
            if len(mlist) != 2:
                continue
            (_, st1, s1, e1), (_, st2, s2, e2) = mlist
            if st1 == st2:
                continue
            fs, _ = (s1, e1) if st1 == 1 else (s2, e2)
            _, re_ = (s2, e2) if st1 == 1 else (s1, e1)
            circ_fr_span = ((re_ % L) - (fs % L)) % L
            if 0 < circ_fr_span <= 950:
                inward_spans.append(circ_fr_span)

        ins_p99 = int(np.percentile(inward_spans, 99)) if len(inward_spans) >= 20 else 650

        for qname, mlist in pair_aln.items():
            if len(mlist) != 2:
                continue
            (_, st1, s1, e1), (_, st2, s2, e2) = mlist
            if st1 == st2:
                continue
            fs, fe = (s1, e1) if st1 == 1 else (s2, e2)
            rs, re_ = (s2, e2) if st1 == 1 else (s1, e1)
            fwd_s, fwd_e = fs % L, fe % L
            rev_s, rev_e = rs % L, re_ % L
            circ_fr_span = (rev_e - fwd_s) % L
            if 0 < circ_fr_span <= max(950, ins_p99 + 200):
                continue

            jtype_rf = classify_avian_seam_coordinates(fwd_e, rev_s, lm)
            jtype_skip = ""
            if (ins_p99 + 450) <= circ_fr_span <= 3000:
                jtype_skip = classify_avian_seam_coordinates(fwd_e, rev_s, lm)
            jt = jtype_rf or jtype_skip
            if jt and not (vntr_base_mask[fwd_e] and vntr_base_mask[rev_s]):
                if jt == "BACKJUMP_CR" and (vntr_base_mask[fwd_e] or vntr_base_mask[rev_s]) and (fwd_e - rev_s) < 600:
                    continue
                cand_discord_obs.append((jt, fwd_e, rev_s))
            elif 1050 < circ_fr_span < (L - 350):
                if fwd_s < (lm.cyb_start - 300) and rev_s < (lm.cyb_start - 300):
                    bg_discord_count += 1

        disc_clusters: List[Tuple[str, List[int], List[int]]] = []
        for jt, ex_p, en_p in cand_discord_obs:
            placed = False
            for c_jt, ex_list, en_list in disc_clusters:
                if c_jt == jt and abs(ex_p - float(np.mean(ex_list))) <= 350 and abs(en_p - float(np.mean(en_list))) <= 350:
                    ex_list.append(ex_p)
                    en_list.append(en_p)
                    placed = True
                    break
            if not placed:
                disc_clusters.append((jt, [ex_p], [en_p]))

        bb_span_kb = max(2.0, (lm.cyb_start - 450) / 1000.0)
        exp_box_bg = (bg_discord_count / bb_span_kb) * 0.65

        for c_jt, ex_list, en_list in disc_clusters:
            cnt = len(ex_list)
            med_ex = int(np.median(ex_list))
            med_en = int(np.median(en_list))
            bk = _bin_key(c_jt, med_ex, med_en)
            has_split_anchor = seam_bins[bk]["splits"] >= 1
            if cnt < 2 and not has_split_anchor:
                continue
            if bg_discord_count >= 4 and cnt < max(3, int(math.ceil(4.5 * max(0.5, exp_box_bg)))) and not has_split_anchor:
                continue
            seam_bins[bk]["discord"] += cnt
            seam_bins[bk]["ex_pts"].extend(ex_list)
            seam_bins[bk]["en_pts"].extend(en_list)

        def _build_clip_hotspots(raw_d: Dict[int, List[Tuple[str, str, bool]]], is_5p: bool):
            positions = sorted(raw_d.keys())
            used = set()
            hotspots = []
            for p in positions:
                if p in used or p < max(0, lm.cyb_start - 200):
                    continue
                grp = []
                for p2 in range(p - 4, p + 5):
                    if p2 in raw_d:
                        used.add(p2)
                        grp.extend(raw_d[p2])
                if len(grp) < 3:
                    continue
                adj_items = [((s[-16:] if is_5p else s[:16]), s, qn, r1f) for s, qn, r1f in grp if len(s) >= 16]
                if not adj_items:
                    continue
                motif_counts = Counter(m for m, _, _, _ in adj_items)
                n_distinct_strong = sum(1 for _, mc in motif_counts.items() if mc >= 4)
                for modal_m, top_c in motif_counts.most_common(2):
                    if top_c < 3 or (top_c < 4 and (top_c / len(adj_items)) < 0.50):
                        continue
                    matching = [(s, qn, r1f) for m, s, qn, r1f in adj_items if m == modal_m]
                    rep_s = max((s for s, _, _ in matching), key=len)
                    hotspots.append((p, len(matching), rep_s, [(qn, r1f) for _, qn, r1f in matching], n_distinct_strong))
            return hotspots

        hot3 = _build_clip_hotspots(clip3_raw, False)
        hot5 = _build_clip_hotspots(clip5_raw, True)

        for p_ex, n3, c3_seq, qlist3, _ in hot3:
            for p_en, n5, c5_seq, qlist5, n_strong5 in hot5:
                jt = classify_avian_seam_coordinates(p_ex, p_en, lm)
                if not jt:
                    continue
                if vntr_base_mask[p_ex] and vntr_base_mask[p_en]:
                    continue
                br_ov = find_clip_bridge_overlap(c3_seq, c5_seq)
                mate_links = 0
                for qn, r1f in qlist3:
                    for mr1, mst, ms, me in mate_index_by_q.get(qn, []):
                        if mr1 != r1f and mst == -1 and abs((ms % L) - p_en) <= 520:
                            mate_links += 1
                for qn, r1f in qlist5:
                    for mr1, mst, ms, me in mate_index_by_q.get(qn, []):
                        if mr1 != r1f and mst == 1 and abs(((me % L) - p_ex)) <= 520:
                            mate_links += 1

                y_junc_step = False
                if (
                    not is_wave_lib
                    and jt in ("BACKJUMP_BLOCK", "BACKJUMP_CR")
                    and p_ex >= (L - 380)
                    and p_en <= (lm.cr_start + 150)
                    and n3 >= 6
                    and (n5 >= 6 or n_strong5 >= 2)
                ):
                    left_m = (bin_mids >= max(bb_start, lm.cyb_start - 900)) & (bin_mids < max(bb_start + 200, p_en - 80)) & (~vntr_spike_mask)
                    right_m = (bin_mids >= p_en) & (bin_mids <= p_ex) & (~vntr_spike_mask)
                    cnr_left = float(np.median(clean_bin_cnr[left_m])) if np.any(left_m) else 1.0
                    cnr_right = float(np.median(clean_bin_cnr[right_m])) if np.any(right_m) else 1.0
                    repeat_tail_match = subseq_k4_cosine(c3_seq, c5_seq) >= 0.60
                    if cnr_right >= 1.45 and (cnr_right - cnr_left) >= 0.38 and (n_strong5 >= 2 or repeat_tail_match):
                        y_junc_step = True

                if br_ov or mate_links >= 2 or y_junc_step:
                    bk = _bin_key(jt, p_ex, p_en)
                    if br_ov:
                        added_support = min(n3, n5)
                    elif mate_links >= 2:
                        added_support = max(2, mate_links)
                    else:
                        added_support = min(n3, max(6, n5))
                    seam_bins[bk]["clip_bridge"] = max(seam_bins[bk]["clip_bridge"], added_support)
                    seam_bins[bk]["ex_pts"].append(p_ex)
                    seam_bins[bk]["en_pts"].append(p_en)
                    if br_ov and not seam_bins[bk]["bridge_seq"]:
                        seam_bins[bk]["bridge_seq"] = br_ov

        cassette_reads: List[str] = []
        for qn in cassette_qnames:
            cassette_reads.extend(all_reads_by_q.get(qn, []))
        dbg_contigs = assemble_local_cassette_dbg_contigs(
            cassette_reads, pol_seq, lm, bb_median, mm2_bin, vntr_base_mask
        )
        for c_seq, d_ex, d_en, d_jt in dbg_contigs:
            bk = _bin_key(d_jt, d_ex, d_en)
            seam_bins[bk]["dbg"] = True
            seam_bins[bk]["ex_pts"].append(d_ex)
            seam_bins[bk]["en_pts"].append(d_en)
            if not seam_bins[bk]["bridge_seq"]:
                seam_bins[bk]["bridge_seq"] = c_seq[:120]

    clusters: List[SeamCluster] = []
    for (jt, b_ex, b_en), d in seam_bins.items():
        ex_final = int(np.median(d["ex_pts"])) if d["ex_pts"] else b_ex
        en_final = int(np.median(d["en_pts"])) if d["en_pts"] else b_en
        sc = SeamCluster(
            junc_type=jt,
            exit_pos=ex_final,
            entry_pos=en_final,
            n_split_reads=int(d["splits"]),
            n_clip_bridge_reads=int(d["clip_bridge"]),
            n_discordant_pairs=int(d["discord"]),
            dbg_unitig_supported=bool(d["dbg"]),
            bridge_consensus_seq=str(d["bridge_seq"]),
        )
        if sc.total_support >= 2:
            clusters.append(sc)
    clusters.sort(key=lambda c: c.total_support, reverse=True)

    nd6_mask = (bin_mids >= lm.trnp_start) & (bin_mids < lm.cr_start) if nd6_present else np.zeros(len(bin_mids), dtype=bool)
    cr_mask = (bin_mids >= lm.cr_start) & (bin_mids < lm.cr_end)
    dup_iv = (max(bb_end, lm.cyb_end - 650), L)
    dup_mask = (bin_mids >= dup_iv[0]) & (bin_mids < dup_iv[1])
    rrna_mask = (bin_mids >= 100) & (bin_mids < min(bb_end, 2600))

    cnr_nd6 = float(np.median(bin_cnr[nd6_mask])) if np.any(nd6_mask) else 0.0
    cr_raw_mean = float(np.mean(cov[lm.cr_start : lm.cr_end])) if lm.cr_end > lm.cr_start else 0.0
    cnr_cr = float(np.median(clean_bin_cnr[cr_mask])) if np.any(cr_mask) else (cr_raw_mean / max(1.0, bb_median))
    cnr_dup = float(np.median(clean_bin_cnr[dup_mask])) if np.any(dup_mask) else cnr_cr
    cnr_rrna = float(np.percentile(bin_cnr[rrna_mask], 80)) if np.any(rrna_mask) else 1.0

    dup_bins_clean = clean_bin_cnr[dup_mask]
    if len(dup_bins_clean) >= 5:
        peak_500_cnr = float(np.max(np.convolve(dup_bins_clean, np.ones(5) / 5.0, mode="valid")))
    elif len(dup_bins_clean) > 0:
        peak_500_cnr = float(np.mean(dup_bins_clean))
    else:
        peak_500_cnr = cnr_dup

    top_cluster = clusters[0] if clusters else None
    if top_cluster is not None:
        if top_cluster.junc_type in ("BACKJUMP_BLOCK", "BACKJUMP_CR", "TRANSPOSED_CR_SEAM") and top_cluster.exit_pos > top_cluster.entry_pos:
            sp_mask = (bin_mids >= top_cluster.entry_pos) & (bin_mids <= top_cluster.exit_pos) & (~vntr_spike_mask)
            cnr_seam_span = float(np.median(clean_bin_cnr[sp_mask])) if np.any(sp_mask) else peak_500_cnr
        else:
            cnr_seam_span = max(cnr_cr, peak_500_cnr)
    else:
        cnr_seam_span = cnr_dup

    vntr_dil_het = np.zeros(L, dtype=bool)
    for bi, is_v in enumerate(vntr_spike_mask):
        if is_v:
            vntr_dil_het[max(0, bi * win_size - 100) : min(L, (bi + 1) * win_size + 100)] = True

    sorted_bc = np.sort(base_counts, axis=1)
    tot_bc = np.sum(base_counts, axis=1)
    second_bc = sorted_bc[:, 2]
    with np.errstate(divide="ignore", invalid="ignore"):
        af_second = np.where(tot_bc >= 15, second_bc / np.maximum(1, tot_bc), 0.0)
        af_ld = np.where(tot_bc >= 8, second_bc / np.maximum(1, tot_bc), 0.0)
    is_pseudo_het = (tot_bc >= 15) & (second_bc >= 4) & (af_second >= 0.20) & (af_second <= 0.80) & (~vntr_dil_het)
    is_numt_het_ld = (tot_bc >= 8) & (second_bc >= 3) & (af_ld >= 0.20) & (af_ld <= 0.80) & (~vntr_dil_het)

    het_pos = np.where(is_pseudo_het)[0]
    het_afs = af_second[het_pos]
    het_dup = int(np.sum(is_pseudo_het[dup_iv[0] : dup_iv[1]]))
    het_bb = int(np.sum(is_pseudo_het[bb_start:bb_end]))
    numt_het_bb_ld = int(np.sum(is_numt_het_ld[bb_start:bb_end]))
    het_per_kb_dup = 1000.0 * het_dup / max(1, dup_iv[1] - dup_iv[0])
    het_per_kb_bb = 1000.0 * het_bb / max(1, bb_end - bb_start)
    het_enriched = (het_dup >= 5) and (het_per_kb_dup >= 2.0) and (het_per_kb_dup >= 4.0 * max(0.25, het_per_kb_bb))

    n_splits_tot = sum(c.n_split_reads for c in clusters)
    n_clip_br_tot = sum(c.n_clip_bridge_reads for c in clusters)
    n_disc_tot = sum(c.n_discordant_pairs for c in clusters)
    n_fwd_skip = sum(c.total_support for c in clusters if c.junc_type == "FWD_SKIP_SANDWICH")
    tot_junc = sum(c.total_support for c in clusters)
    min_junc = compute_depth_scaled_seam_floor(bb_median)

    has_sandwich_dual = any(c.junc_type == "FWD_SKIP_SANDWICH" for c in clusters) and any(
        c.junc_type in ("BACKJUMP_BLOCK", "BACKJUMP_CR") for c in clusters
    )

    is_numt_storm = (tot_junc < min_junc) and (cnr_nd6 < 1.35) and (
        (het_bb >= 18 and het_per_kb_bb >= 1.5)
        or (numt_het_bb_ld >= 22 and tot_junc == 0)
        or (cnr_rrna >= 1.75 and numt_het_bb_ld >= 10 and het_dup == 0)
    )

    exp_nd6_reads_1x = max(4.0, 1.8 * bb_median)
    nd6_present_in_reads = (not nd6_present) and (nd6_unmapped_read_hits >= max(5, int(0.35 * exp_nd6_reads_1x)))
    cr_end_clip_wall = sum(len(v) for p, v in clip5_raw.items() if p >= L - 120) + sum(len(v) for p, v in clip3_raw.items() if p >= L - 120)
    is_go3_nd6_loopout = (not nd6_present) and (raw_L >= 15800) and (
        nd6_present_in_reads
        or cnr_cr >= 1.45
        or tot_junc >= min_junc
        or cr_end_clip_wall >= max(12, int(0.40 * bb_median))
    )
    if nd6_present_in_reads:
        warnings.append(f"UNMAPPED_ND6_READS_RESCUED_FROM_FASTQ(n={nd6_unmapped_read_hits})")

    has_high_multiplicity_scar = (not is_wave_lib) and (not is_numt_storm) and (tot_junc >= max(12, int(0.35 * bb_median)))

    low_cov_hold = bb_median < min_depth
    min_elev_with_seams = 1.38 if not is_wave_lib else max(1.48, min(1.75, bb_p99 - 0.05))

    if low_cov_hold:
        warnings.append(f"LOW_COVERAGE_HOLD_INCONCLUSIVE(depth={bb_median:.1f}x<min={min_depth:.1f}x)")
        verdict = "INCONCLUSIVE_LOW_DEPTH"
        pred_arch = "INCONCLUSIVE_LOW_DEPTH"
        conf = "LOW"
        interp = (
            f"LOW-COVERAGE HOLD: Avian single-copy backbone median depth ({bb_median:.1f}x) is below "
            f"{min_depth:.1f}x; held inconclusive."
        )
    elif is_go3_nd6_loopout:
        verdict = "COLLAPSED_GO3_SANDWICH_DETECTED"
        pred_arch = "GO3_or_GO4_ND6_LoopOut_Artifact"
        tot_junc = max(tot_junc, nd6_unmapped_read_hits)
        conf = "HIGH"
        interp = (
            f"Definitive GO-3/GO-4 CR1->CR2 loop-out collapse on `{rec.id}`: assembly deleted `trnP-ND6-trnE` "
            f"while raw reads prove intact `ND6` in the bird (rescued ND6 reads={nd6_unmapped_read_hits}, "
            f"CR CNR={cnr_cr:.2f}x, seams={tot_junc}, terminal clip-wall={cr_end_clip_wall})."
        )
    elif lm.already_uncollapsed_2cr and cnr_dup < 1.42 and cnr_nd6 < 1.42:
        verdict = "VERIFIED_UNCOLLAPSED_DUPLICATION"
        pred_arch = lm.canonical_go if lm.canonical_go != "GO1_Ancestral_SingleCR" else "GO3_or_Tandem_2CR"
        conf = "HIGH"
        interp = (
            f"Assembly `{rec.id}` ALREADY resolves duplicated copies ({pred_arch}) at balanced ~1.0x copy-union "
            f"depth (ND6 CNR={cnr_nd6:.2f}x, cassette CNR={cnr_dup:.2f}x); no additional collapsed copy detected."
        )
    elif is_numt_storm:
        warnings.append(f"NUMT_PILEUP_FILTERED(backbone_het={max(het_bb, numt_het_bb_ld)},rrna_cnr={cnr_rrna:.2f}x,seams=0)")
        verdict = "VERIFIED_SINGLE_COPY_1CR"
        pred_arch = "GO1_Ancestral_SingleCR"
        conf = "HIGH"
        interp = (
            f"Confirmed single-copy 1CR (ND6 CNR={cnr_nd6:.2f}x, seams=0); nuclear NUMT pileup filtered "
            f"(backbone SNPs={max(het_bb, numt_het_bb_ld)}, rRNA CNR={cnr_rrna:.2f}x)."
        )
    elif tot_junc >= min_junc and (
        max(peak_500_cnr, cnr_seam_span, cnr_cr, cnr_nd6) >= min_elev_with_seams
        or has_high_multiplicity_scar
        or (has_sandwich_dual and max(peak_500_cnr, cnr_cr, cnr_seam_span) >= 1.15)
        or (
            not is_wave_lib
            and n_splits_tot >= 3
            and n_disc_tot >= 3
            and tot_junc >= max(6, 2 * min_junc)
            and max(peak_500_cnr, cnr_seam_span, cnr_cr) >= 1.15
        )
    ):
        if cnr_nd6 < 1.30 and (has_sandwich_dual or n_fwd_skip >= 2):
            verdict = "COLLAPSED_GO3_SANDWICH_DETECTED"
            pred_arch = "GO3_DupCR_Sandwich"
        elif cnr_nd6 >= 1.30 or (
            top_cluster is not None
            and top_cluster.junc_type == "BACKJUMP_BLOCK"
            and top_cluster.entry_pos <= (lm.nd6_start + 50)
            and cnr_seam_span >= 1.35
        ):
            verdict = "COLLAPSED_GO_FD_DETECTED"
            pred_arch = "GO2_FullBlockDup_GO_FD"
        else:
            verdict = "COLLAPSED_CR_DUP_DETECTED"
            pred_arch = "GO3_or_Tandem_2CR"

        conf = "HIGH" if (tot_junc >= max(4, min_junc + 1) and (peak_500_cnr >= 1.55 or has_high_multiplicity_scar)) else "MODERATE_HIGH"
        t_desc = f"{top_cluster.junc_type}[{top_cluster.exit_pos}->{top_cluster.entry_pos}]" if top_cluster else "NA"
        interp = (
            f"Definitive avian collapsed duplication ({pred_arch}) on `{rec.id}`: "
            f"ND6 CNR={cnr_nd6:.2f}x, CR CNR={cnr_cr:.2f}x, Seam-Span CNR={cnr_seam_span:.2f}x, Peak500={peak_500_cnr:.2f}x, "
            f"clustered seams={tot_junc} [splits={n_splits_tot}, clip-bridge={n_clip_br_tot}, pairs={n_disc_tot}, "
            f"DBG={len(dbg_contigs)}] at {t_desc}."
        )
    elif is_truncated_partial:
        verdict = "INCOMPLETE_PARTIAL_MITOGENOME"
        pred_arch = "PARTIAL_REFERENCE_CANNOT_CERTIFY_1CR"
        conf = "HIGH"
        interp = (
            f"PRE-FLIGHT COMPLETENESS FAIL: Assembly `{rec.id}` ({raw_L} bp, {lm.canonical_go}) is a truncated/partial "
            f"mitogenome (<15,800 bp or missing CYB/CR) and cannot be certified as a complete avian 1CR genome."
        )
    elif (
        not is_wave_lib
        and not is_numt_storm
        and (
            (cnr_nd6 >= 1.45 and cnr_cr >= 1.45 and peak_500_cnr >= 1.70)
            or (not np.any(vntr_spike_mask) and cnr_cr >= 1.65 and peak_500_cnr >= 1.95)
            or (peak_500_cnr >= 1.65 and het_enriched)
        )
    ):
        warnings.append("GRAY_ELEVATED_CASSETTE_WITHOUT_CLUSTERED_SEAM")
        verdict = "SUSPECT_UNRESOLVED_DUPLICATION"
        pred_arch = "SUSPECT_2CR_VERIFY_LONG_READS"
        conf = "MODERATE"
        interp = (
            f"GRAY CALL: Cassette copy-number plateau (ND6={cnr_nd6:.2f}x, CR={cnr_cr:.2f}x, Peak500={peak_500_cnr:.2f}x) "
            f"without clustered seams ({tot_junc}); verify with same-individual reads or long-read assembly."
        )
    else:
        verdict = "VERIFIED_SINGLE_COPY_1CR"
        pred_arch = lm.canonical_go
        conf = "HIGH" if bb_median >= 20.0 else "MODERATE"
        if bb_median < 15.0:
            warnings.append(f"BORDERLINE_LOW_COVERAGE_CAUTION(depth={bb_median:.1f}x<15.0x)")
        interp = (
            f"Assembly `{rec.id}` is verified complete single-copy ({lm.canonical_go}): "
            f"ND6 CNR={cnr_nd6:.2f}x, CR CNR={cnr_cr:.2f}x, Peak500={peak_500_cnr:.2f}x, clustered seams={tot_junc}."
        )

    nd6_raw_mean = float(np.mean(cov[lm.nd6_start : lm.nd6_end])) if (nd6_present and lm.nd6_end > lm.nd6_start) else 0.0
    res = AvianScanResultV3(
        sample_id=sample_id,
        assembly_id=rec.id,
        assembly_length_bp=raw_L,
        polished_length_bp=L,
        assembly_canonical_go=lm.canonical_go,
        predicted_true_architecture=pred_arch,
        reads_processed=n_input_reads,
        mapped_mt_reads=mapped_mt_reads,
        backbone_median_depth=round(bb_median, 2),
        backbone_mov5_cv=round(bb_cv, 4),
        backbone_mov5_p99=round(bb_p99, 3),
        nd6_raw_mean_depth=round(nd6_raw_mean, 2),
        cr_raw_mean_depth=round(cr_raw_mean, 2),
        cnr_nd6_gc_corrected=round(cnr_nd6, 3),
        cnr_cr_gc_corrected=round(cnr_cr, 3),
        cnr_full_dup_gc_corrected=round(cnr_dup, 3),
        cnr_seam_span_gc_corrected=round(cnr_seam_span, 3),
        peak_500bp_dup_cnr=round(peak_500_cnr, 3),
        n_backjump_split_reads=n_splits_tot,
        n_clip_bridge_reads=n_clip_br_tot,
        n_outward_discordant_pairs=n_disc_tot,
        n_forward_skip_seams=n_fwd_skip,
        n_dbg_junction_contigs=len(dbg_contigs),
        n_total_junction_support=tot_junc,
        top_seam_exit_pos=top_cluster.exit_pos if top_cluster else -1,
        top_seam_entry_pos=top_cluster.entry_pos if top_cluster else -1,
        top_seam_type=top_cluster.junc_type if top_cluster else ("ND6_LOOPOUT" if is_go3_nd6_loopout else "NONE"),
        pseudo_het_sites_dup=het_dup,
        pseudo_het_per_kb_dup=round(het_per_kb_dup, 2),
        pseudo_het_sites_backbone=het_bb,
        pseudo_het_per_kb_backbone=round(het_per_kb_bb, 2),
        reference_snps_polished=n_pol_snps,
        reference_indels_polished=n_pol_indels,
        verdict=verdict,
        confidence=conf,
        interpretation=interp,
        max_100bp_cnr=round(max_bin_cnr, 3),
        min_seam_threshold_used=min_junc,
        low_coverage_hold=low_cov_hold,
        is_10x_Or_Wave_Library=is_wave_lib,
        qc_warnings=warnings,
        tool_version=__version__,
    )

    prefix = out_dir / sample_id
    Path(f"{prefix}.summary.json").write_text(json.dumps(asdict(res), indent=2), encoding="utf-8")
    with Path(f"{prefix}.windows.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["bin_start", "bin_mid", "gc_frac", "raw_depth", "gc_corrected_cnr"])
        for s, m, g, d, c in zip(bin_starts, bin_mids, bin_gc, bin_raw_depth, bin_cnr):
            w.writerow([int(s), int(m), round(float(g), 4), round(float(d), 2), round(float(c), 4)])

    if clusters and ("COLLAPSED" in verdict):
        j_lines = []
        for idx_c, sc in enumerate(clusters, start=1):
            if sc.bridge_consensus_seq:
                j_lines.append(
                    f">{sample_id}_seam{idx_c}_{sc.junc_type}_{sc.exit_pos}_to_{sc.entry_pos}_support{sc.total_support}\n"
                    f"{sc.bridge_consensus_seq}"
                )
        for idx_d, (u_seq, d_ex, d_en, d_jt) in enumerate(dbg_contigs, start=1):
            j_lines.append(f">{sample_id}_dbg_contig{idx_d}_{d_jt}_{d_ex}_to_{d_en}\n{u_seq}")
        if j_lines:
            Path(f"{prefix}.junction_contigs.fasta").write_text("\n".join(j_lines) + "\n", encoding="utf-8")

    _plot_avian_v3_diagnostic(
        res, bin_mids, bin_cnr, clean_bin_cnr, vntr_spike_mask, het_pos, het_afs, lm, clusters, Path(f"{prefix}.diagnostic.png")
    )
    return res
