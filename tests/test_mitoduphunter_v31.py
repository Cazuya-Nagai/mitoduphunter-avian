"""Standalone pytest suite for MitoDupHunter-Avian v3.1.0 covering all 8 core locks & CLI subcommands.

Runs 100% offline and self-contained using bundled avian anchor sequences — zero external repository paths.
"""
from __future__ import annotations

import importlib.resources as pkg_resources
import io
import json
import random
import tempfile
from pathlib import Path
from typing import Tuple

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from mitoduphunter_avian.cli import main as cli_main
from mitoduphunter_avian.resources import revcomp
from mitoduphunter_avian.scanner import scan_avian_mitogenome_v31


def _dna_chunk(length: int, seed: int, gc: float = 0.46) -> str:
    rng = random.Random(seed)
    weights = [(1.0 - gc) / 2, gc / 2, gc / 2, (1.0 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=weights, k=length))


def _load_bundled_avian_blocks() -> dict[str, str]:
    """Construct realistic avian gene blocks directly from bundled `anchors_nucl.fna` & `avian_nd6_refs.fna`."""
    data_pkg = pkg_resources.files("mitoduphunter_avian.data")
    nucl_txt = data_pkg.joinpath("anchors_nucl.fna").read_text(encoding="utf-8")
    prot_txt = data_pkg.joinpath("anchors_prot.faa").read_text(encoding="utf-8")
    nd6_txt = data_pkg.joinpath("avian_nd6_refs.fna").read_text(encoding="utf-8")

    genes: dict[str, str] = {}
    for rec in SeqIO.parse(io.StringIO(nucl_txt), "fasta"):
        feat = rec.id.split("__")[0]
        if feat not in genes:
            genes[feat] = str(rec.seq).upper()

    # Back-translate COX1, ND5, CYB using vertebrate mitochondrial codons (TGA=W, ATA=M)
    codon_map = {
        "A": "GCC", "R": "CGA", "N": "AAC", "D": "GAC", "C": "TGC",
        "Q": "CAA", "E": "GAA", "G": "GGA", "H": "CAC", "I": "ATC",
        "L": "CTA", "K": "AAA", "M": "ATA", "F": "TTC", "P": "CCC",
        "S": "TCC", "T": "ACC", "W": "TGA", "Y": "TAC", "V": "GTA", "*": "TAA",
    }
    for rec in SeqIO.parse(io.StringIO(prot_txt), "fasta"):
        feat = rec.id.split("__")[0]
        if feat in ("COX1", "ND5", "CYB") and feat not in genes:
            genes[feat] = "".join(codon_map.get(aa, "GCC") for aa in str(rec.seq).upper())

    nd6_rec = next(SeqIO.parse(io.StringIO(nd6_txt), "fasta"))
    # ND6 is encoded on the light (-) strand in standard heavy-strand (+) avian assemblies!
    genes["ND6_minus"] = revcomp(str(nd6_rec.seq).upper())
    genes["trnP_minus"] = revcomp(genes["trnP"])
    genes["trnE_minus"] = revcomp(genes["trnE"])
    return genes


def _build_synthetic_avian_genomes() -> dict[str, str]:
    g = _load_bundled_avian_blocks()
    cr_core = _dna_chunk(1180, seed=701, gc=0.38)
    backbone = (
        g["trnF"]
        + g["rrnS5p"]
        + _dna_chunk(3800, seed=101, gc=0.45)
        + g["COX1"]
        + _dna_chunk(5200, seed=202, gc=0.46)
        + g["ND5"]
        + _dna_chunk(350, seed=303, gc=0.44)
    )
    cyb = g["CYB"]
    tt = g["trnT"]
    tp = g["trnP_minus"]
    nd6 = g["ND6_minus"]
    te = g["trnE_minus"]

    # 1. Canonical complete GO-1 1CR (~16.8 kb)
    go1_1cr = backbone + cyb + tt + tp + nd6 + te + cr_core

    # 2. True uncollapsed GO-2 (GO-FD) with psiCYB + duplicated T-P-ND6-E-CR
    psi_cyb = cyb[580:]
    go2_true = backbone + cyb + tt + tp + nd6 + te + cr_core + psi_cyb + tt + tp + nd6 + te + cr_core

    # 3. True GO-3 sandwich (CYB - trnT - CR1 - trnP - ND6 - trnE - CR2)
    go3_true = backbone + cyb + tt + cr_core + tp + nd6 + te + cr_core

    # 4. GO-3 CR1->CR2 loop-out ND6-deleted assembly (>=15.8 kb: padded backbone + CYB + trnT + CR, missing P-ND6-E)
    go3_nd6_deleted = _dna_chunk(900, seed=404, gc=0.45) + backbone + cyb + tt + cr_core

    # 5. Truncated partial mitogenome (<15.8 kb: 14.3 kb)
    partial_14kb = go1_1cr[:14300]

    # 6. GO-1 1CR carrying a 2.2-kb tandem CR VNTR minisatellite array
    vntr_unit = "ATGCGTTACCTGAA" * 2  # 28-bp repeat unit
    go1_vntr = backbone + cyb + tt + tp + nd6 + te + cr_core[:600] + (vntr_unit * 80) + cr_core[600:]

    return {
        "go1_1cr": go1_1cr,
        "go2_true": go2_true,
        "go3_true": go3_true,
        "go3_nd6_deleted": go3_nd6_deleted,
        "partial_14kb": partial_14kb,
        "go1_vntr": go1_vntr,
    }


def _sim_pe(seq: str, n_pairs: int, out_dir: Path, tag: str, seed: int = 42, rlen: int = 150, ins: int = 360) -> Tuple[Path, Path]:
    rng = random.Random(seed)
    L = len(seq)
    circ = seq + seq[: ins + 200]
    r1 = out_dir / f"{tag}_R1.fq"
    r2 = out_dir / f"{tag}_R2.fq"
    qual = "I" * rlen
    with r1.open("w", encoding="utf-8") as f1, r2.open("w", encoding="utf-8") as f2:
        for i in range(n_pairs):
            st = rng.randrange(L)
            frag = circ[st : st + ins]
            s1 = frag[:rlen]
            s2 = revcomp(frag[-rlen:])
            f1.write(f"@{tag}_{i}/1\n{s1}\n+\n{qual}\n")
            f2.write(f"@{tag}_{i}/2\n{s2}\n+\n{qual}\n")
    return r1, r2


@pytest.fixture(scope="module")
def synth_genomes() -> dict[str, str]:
    return _build_synthetic_avian_genomes()


def test_01_verified_single_copy_1cr(synth_genomes, tmp_path: Path):
    fa = tmp_path / "go1.fa"
    fa.write_text(f">synth_GO1_1CR\n{synth_genomes['go1_1cr']}\n", encoding="utf-8")
    r1, r2 = _sim_pe(synth_genomes["go1_1cr"], 1800, tmp_path, "go1", seed=11)
    res = scan_avian_mitogenome_v31("t_go1", fa, r1, r2, tmp_path / "out", threads=2)
    assert res.verdict == "VERIFIED_SINGLE_COPY_1CR"
    assert res.n_total_junction_support == 0


def test_02_collapsed_gofd_and_go3_sandwich(synth_genomes, tmp_path: Path):
    fa_col = tmp_path / "col_1cr.fa"
    fa_col.write_text(f">collapsed_1CR\n{synth_genomes['go1_1cr']}\n", encoding="utf-8")

    # (2a) Collapsed GO-2 (GO-FD)
    r1_g2, r2_g2 = _sim_pe(synth_genomes["go2_true"], 2400, tmp_path, "go2", seed=22)
    res_g2 = scan_avian_mitogenome_v31("t_go2_col", fa_col, r1_g2, r2_g2, tmp_path / "out_g2", threads=2)
    assert res_g2.verdict == "COLLAPSED_GO_FD_DETECTED"
    assert res_g2.cnr_nd6_gc_corrected >= 1.45
    assert res_g2.n_total_junction_support >= 5

    # (2b) Collapsed GO-3 sandwich (single-copy ND6 ~1.0x + dual seams)
    r1_g3, r2_g3 = _sim_pe(synth_genomes["go3_true"], 2400, tmp_path, "go3", seed=33)
    res_g3 = scan_avian_mitogenome_v31("t_go3_col", fa_col, r1_g3, r2_g3, tmp_path / "out_g3", threads=2)
    assert res_g3.verdict == "COLLAPSED_GO3_SANDWICH_DETECTED"
    assert res_g3.cnr_nd6_gc_corrected < 1.30


def test_03_go3_nd6_loopout_deletion_rescue(synth_genomes, tmp_path: Path):
    fa_del = tmp_path / "nd6_deleted.fa"
    fa_del.write_text(f">nd6_loopout_ref\n{synth_genomes['go3_nd6_deleted']}\n", encoding="utf-8")
    r1, r2 = _sim_pe(synth_genomes["go3_true"], 2200, tmp_path, "loopout", seed=44)
    res = scan_avian_mitogenome_v31("t_loopout", fa_del, r1, r2, tmp_path / "out_loop", threads=2)
    assert res.verdict == "COLLAPSED_GO3_SANDWICH_DETECTED"
    assert res.predicted_true_architecture == "GO3_or_GO4_ND6_LoopOut_Artifact"
    assert any("UNMAPPED_ND6_READS_RESCUED_FROM_FASTQ" in w for w in res.qc_warnings)


def test_04_uncollapsed_intact_2cr(synth_genomes, tmp_path: Path):
    fa_2cr = tmp_path / "intact_2cr.fa"
    fa_2cr.write_text(f">intact_GO2\n{synth_genomes['go2_true']}\n", encoding="utf-8")
    r1, r2 = _sim_pe(synth_genomes["go2_true"], 2200, tmp_path, "uncol", seed=55)
    res = scan_avian_mitogenome_v31("t_uncol", fa_2cr, r1, r2, tmp_path / "out_uncol", threads=2)
    assert res.verdict == "VERIFIED_UNCOLLAPSED_DUPLICATION"


def test_05_incomplete_partial_mitogenome_lock(synth_genomes, tmp_path: Path):
    fa_part = tmp_path / "partial_14kb.fa"
    fa_part.write_text(f">partial_14300bp\n{synth_genomes['partial_14kb']}\n", encoding="utf-8")
    r1, r2 = _sim_pe(synth_genomes["go1_1cr"], 1800, tmp_path, "part", seed=66)
    res = scan_avian_mitogenome_v31("t_part", fa_part, r1, r2, tmp_path / "out_part", threads=2)
    assert res.verdict == "INCOMPLETE_PARTIAL_MITOGENOME"
    assert res.predicted_true_architecture == "PARTIAL_REFERENCE_CANNOT_CERTIFY_1CR"


def test_06_vntr_and_linear_numt_specificity(synth_genomes, tmp_path: Path):
    # (6a) Giant 2.2-kb CR VNTR in 1CR genome -> no false positive
    fa_v = tmp_path / "go1_vntr.fa"
    fa_v.write_text(f">go1_vntr\n{synth_genomes['go1_vntr']}\n", encoding="utf-8")
    r1_v, r2_v = _sim_pe(synth_genomes["go1_vntr"], 2000, tmp_path, "vntr", seed=77)
    res_v = scan_avian_mitogenome_v31("t_vntr", fa_v, r1_v, r2_v, tmp_path / "out_vntr", threads=2)
    assert res_v.verdict == "VERIFIED_SINGLE_COPY_1CR"

    # (6b) Linear nuclear NUMT spiked at ~8x onto 30x 1CR genome -> no circular seams -> 1CR
    fa_1 = tmp_path / "go1_numt.fa"
    go1 = synth_genomes["go1_1cr"]
    fa_1.write_text(f">go1_numt\n{go1}\n", encoding="utf-8")
    r1_n, r2_n = _sim_pe(go1, 1800, tmp_path, "numt", seed=88)
    seg = list((go1 + go1[:1500])[len(go1) - 1400 : len(go1) + 900])
    for idx in range(10, len(seg) - 10, 14):
        seg[idx] = {"A": "G", "G": "A", "C": "T", "T": "C"}[seg[idx]]
    lin_numt = _dna_chunk(300, seed=901) + "".join(seg) + _dna_chunk(300, seed=902)
    rng = random.Random(89)
    with r1_n.open("a", encoding="utf-8") as f1, r2_n.open("a", encoding="utf-8") as f2:
        for k in range(75):
            sp = rng.randrange(len(lin_numt) - 360)
            frag = lin_numt[sp : sp + 360]
            f1.write(f"@nm_{k}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            f2.write(f"@nm_{k}/2\n{revcomp(frag[-150:])}\n+\n{'I'*150}\n")
    res_n = scan_avian_mitogenome_v31("t_numt", fa_1, r1_n, r2_n, tmp_path / "out_numt", threads=2)
    assert res_n.verdict == "VERIFIED_SINGLE_COPY_1CR"


def test_07_low_depth_hold_below_10x(synth_genomes, tmp_path: Path):
    fa = tmp_path / "low_col.fa"
    fa.write_text(f">low_col\n{synth_genomes['go1_1cr']}\n", encoding="utf-8")
    # ~5x depth (300 pairs * 300 bp / 18,500 bp ~ 4.8x)
    r1, r2 = _sim_pe(synth_genomes["go2_true"], 290, tmp_path, "low5x", seed=99)
    res = scan_avian_mitogenome_v31("t_low5x", fa, r1, r2, tmp_path / "out_low", threads=2, min_depth=10.0)
    assert res.low_coverage_hold is True
    assert res.verdict == "INCONCLUSIVE_LOW_DEPTH"


def test_08_cli_check_deps_and_audit_assembly(synth_genomes, tmp_path: Path, capsys):
    rc = cli_main(["check-deps", "--json"])
    out = capsys.readouterr().out
    payload = json.loads(out)
    assert rc == 0
    assert payload["all_required_ok"] is True
    assert payload["bundled_nd6_17mer_count"] > 1000

    fa = tmp_path / "cli_go1.fa"
    fa.write_text(f">cli_GO1\n{synth_genomes['go1_1cr']}\n", encoding="utf-8")
    out_js = tmp_path / "aud.json"
    rc2 = cli_main(["audit-assembly", "--fasta", str(fa), "--order", "Charadriiformes", "--out-json", str(out_js)])
    assert rc2 == 0
    aud = json.loads(out_js.read_text(encoding="utf-8"))
    assert aud["canonical_gene_order"] == "GO1_Ancestral_SingleCR"
