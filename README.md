# MitoDupHunter-Avian (`v3.1.0`)

**Standalone Structural, GC-Normalized Copy-Number, Unmapped-`ND6` Rescue & Local de Bruijn Graph Engine for Detecting Collapsed Mitochondrial Gene Duplications in Birds (Class Aves)**

[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](pyproject.toml)
[![Taxonomic Scope: Class Aves](https://img.shields.io/badge/Scope-Class%20Aves%20(GO--1..GO--5)-0f766e.svg)](#technical-scope--known-limitations)

---

## Why `MitoDupHunter-Avian`?

Over **42%–43.5%** of avian species carry tandemly duplicated mitochondrial control regions and flanking genes (`CYB – trnT – [CR1] – trnP – ND6 – trnE – [CR2] – trnF`, canonical topologies `GO-2` through `GO-5`), maintained across millions of years by concerted evolution (`98%–100%` sequence identity between paralogous repeats). Because short Illumina reads (`100–150 bp`) — and even reference-guided long-read circularization pipelines (`MitoHiFi`, VGP, DToL) — frequently collapse near-identical `1.5–4.5 kb` cassettes into a single artificial `1CR` (`GO-1`) circle, **nearly half (`~49%`) of duplicated bird mitogenomes in public databases are misannotated as ancestral `1CR`**, or suffer cryptic `CR1 -> CR2` loop-out deletions that erase `ND6`.

**`MitoDupHunter-Avian v3.1.0`** is a zero-configuration, self-contained Python & CLI toolkit dedicated exclusively to **Class Aves** that:
1. **Re-annotates assembled avian mitogenomes** into the five canonical avian gene-order topologies (`GO-1`–`GO-5`) under the vertebrate mitochondrial genetic code (`gencode = 2`) with bundled avian protein, tRNA/rRNA, HMM (`avian_cr_core.hmm`), and conserved `ND6` 17-mer references (`importlib.resources` — zero external database downloads required).
2. **Audits candidate assemblies against paired-end Illumina WGS reads** (local FASTQ or streamed directly from EBI ENA via `--ena-run`) using two-pass cross-individual SNP/indel reference polishing, GC-normalized copy-number profiling, VNTR minisatellite repeat masking, circular `Clip-Bridge` + split-read + mate-pair + `k = 21` local de Bruijn junction reconstruction, and unmapped raw-read `ND6` 17-mer rescue.

---

## Flagship Showcase: Real-World Hidden Duplications Exposed in Public Databases

Across audits of NCBI RefSeq (`NC_*`), GenBank, EBI ENA, the **Vertebrate Genomes Project (`VGP CM*`)**, and **Darwin Tree of Life (`DToL OZ*`)** — including untouched blind `Cohort-2` and `Cohort-3` audits — `MitoDupHunter-Avian v3.1.0` uncovered **34 real public accessions across 31 bird species in 16 orders** carrying previously unflagged collapsed duplications, cryptic `CR1 -> CR2` loop-out `ND6` deletions, unflagged cassette truncations, or unpolished Nanopore homopolymer-indel pseudo-duplications (full machine-readable table in [`benchmarks/RealWorld_Hidden_Duplication_Discoveries.tsv`](benchmarks/RealWorld_Hidden_Duplication_Discoveries.tsv)):

### Summary by Curatorial Category

| Discovery Category | Public Accessions | Unique Species | Key Biological & Database Impact |
| :--- | :---: | :---: | :--- |
| **1. Modern Long-Read Consortium Assemblies (`VGP CM*` / `DToL OZ*`)** | **7** | **7** (5 orders) | Proves reference-guided long-read mitogenome pipelines still collapse `GO-2`/`GO-3` cassettes (*Morus bassanus*, *Mycteria americana*, *Ciconia ciconia*, *Athene noctua*, *Strix aluco*, *Chroicocephalus ridibundus*, *Gavia stellata*) |
| **2. Cryptic `CR1 -> CR2` Loop-Out `ND6`-Deleted GenBank Assemblies** | **5** | **5** (3 orders) | Rescues missing `ND6` directly from unmapped raw Illumina reads via conserved avian 17-mer baits (*Astur gentilis*, *Accipiter nisus*, *Cuculus canorus* [`Cohort-3`], *Strix uralensis*, *Strix aluco*) |
| **3. Collapsed Legacy NCBI RefSeq (`NC_*`) & GenBank `1CR` Mitogenomes** | **19** | **19** (12 orders) | Recovers collapsed `GO-2`/`GO-3`/`GO-4` duplications across 19 historical `1CR` records (including 9 curated RefSeq `NC_*` references & *Larus argentatus* `MN122936.1` [`Cohort-3`]) despite cross-individual divergence |
| **4. Truncated Partial Mitogenomes Quarantined (`< 15.8 kb`)** | **2** | **2** (2 orders) | Blocks incomplete GenBank entries (*Larus canus* `MN122843.1`, *Luscinia luscinia* `MT410894.1`) from false `VERIFIED_SINGLE_COPY_1CR` certification |
| **5. Unpolished ONT Homopolymer-Indel Pseudo-`PsiCR` Remediated** | **1** | **1** (1 order) | 2-pass Illumina polishing corrects 150 `1-bp` ONT deletions in *Mareca falcata* `CM131435.1` (`16,433 -> 16,583 bp`), resolving false `PsiCR` annotation (`Cohort-3`) |
| **Total Public Records Remediated** | **34** | **31** (16 orders) | See [`benchmarks/RealWorld_Hidden_Duplication_Discoveries.md`](benchmarks/RealWorld_Hidden_Duplication_Discoveries.md) for all 34 accessions |

### Highlighted Long-Read Consortium (`VGP` / `DToL`) & `ND6` Loop-Out Discoveries

| Species (Order) | Public Accession (Source) | Prior Database Annotation | `v3.1.0` Verdict (`Revealed Architecture`) | ENA Run (`Depth`) | Seams | Key Forensic Evidence |
| :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| ***Morus bassanus*** (Suliformes) | `CM062610.1` (VGP PacBio + Hi-C) | `1CR` (`16,690 bp`) | `COLLAPSED_GO_FD_DETECTED` (`GO-2`) | `SRR29721577` (`11.1x`) | `4` | **Untouched blind `Cohort-2` discovery**: `ND6 CNR = 2.31x` + mid-`CYB` back-jump `16,457 -> 14,266`; matches Sulidae long-range PCR (Morris-Pocock *et al.* 2010, *BMC Evol. Biol.* **10**, 14) |
| ***Mycteria americana*** (Ciconiiformes) | `CM069219.1` (VGP PacBio + Hi-C) | `1CR` | `COLLAPSED_GO_FD_DETECTED` (`GO-2`) | `SRR25421424` (`12.9x`) | `10` | `ND6 CNR = 2.54x` + `10` mid-`CYB` back-jump seams (`17,003 -> 14,267`) |
| ***Ciconia ciconia*** (Ciconiiformes) | `OZ499936.1` (DToL Long-Read) | `1CR` | `COLLAPSED_CR_DUP_DETECTED` (`psi_CYB + 2CR`) | `SRR11537192` (`112.0x`) | `76` | `51` split reads + `23` Clip-Bridge reads jumping `17,003 -> 14,258` mid-`CYB` |
| ***Athene noctua*** (Strigiformes) | `OZ222771.1` (DToL Long-Read) | `1CR` | `COLLAPSED_CR_DUP_DETECTED` (`2CR`) | `ERR15873990` (`81.4x`) | `44` | `1.5-kb CR` at `2.0x` GC-normalized CNR (`163x` vs `81x`) + `44` circular seams |
| ***Strix aluco*** (Strigiformes) | `OZ495806.1` (DToL Long-Read) | `GO-3` (`1x ND6` + `2CR`) | `COLLAPSED_GO_FD_DETECTED` (`GO-2`) | `SRR11537180` (`121.9x`) | `94` | Collapsed 2nd `ND6` copy (`ND6 CNR = 2.26x`, `261x` vs `122x`) + `94` back-jump seams |
| ***Chroicocephalus ridibundus*** (Charadriiformes) | `OZ001766.1` (ENA `16,816 bp`) | `1CR` | `COLLAPSED_GO_FD_DETECTED` (`GO-2`) | `SRR11679555` (`611.9x`) | `1,348` | `1,348` circular back-jump seams + ~2x cassette copy number |
| ***Gavia stellata*** (Gaviiformes) | `CM061733.1` (VGP Long-Read) | `1CR` | `COLLAPSED_GO_FD_DETECTED` (`GO-2`) | `SRR955797` (`11.8x`) | `11` | `SeamSpan CNR = 1.40x` + `11` seams after 2-pass cross-individual SNP/indel polishing |
| ***Cuculus canorus*** (Cuculiformes) | `MN356128.1` (GenBank) | `1CR` (`ND6` deleted) | `COLLAPSED_GO3_SANDWICH_DETECTED` (`ND6` Loop-Out) | `SRR34955775` (`42.5x`) | `73` | **Untouched blind `Cohort-3` discovery**: `CR1 -> CR2` loop-out deleted `ND6`; `73` intact avian `ND6` 17-mer reads rescued from unmapped FASTQ |
| ***Astur gentilis*** (Accipitriformes) | `MN122867.1` (GenBank) | `1CR` (`ND6` deleted) | `COLLAPSED_GO3_SANDWICH_DETECTED` (`ND6` Loop-Out) | `SRR21034918` (`128.5x`) | `322` | Assembly jumped `CR1 -> CR2` deleting `trnP–ND6–trnE`; intact `ND6` rescued from unmapped reads |
| ***Accipiter nisus*** (Accipitriformes) | `MN122826.1` (GenBank) | `1CR` (`ND6` deleted) | `COLLAPSED_GO3_SANDWICH_DETECTED` (`ND6` Loop-Out) | `SRR18767723` (`11.0x`) | `44` | Unmapped raw-read `ND6` 17-mer rescue + `44` circular `CR` seams at `11.0x` |
| ***Strix uralensis*** (Strigiformes) | `KU237289.1` (GenBank) | `1CR` (`ND6` deleted) | `COLLAPSED_GO3_SANDWICH_DETECTED` (`ND6` Loop-Out) | `SRR32094466` (`21.9x`) | `17` | Unmapped raw-read `ND6` 17-mer rescue + `17` circular `CR` seams |
| ***Strix aluco*** (Strigiformes) | `MN122823.1` (GenBank) | `1CR` (`ND6` deleted) | `COLLAPSED_GO3_SANDWICH_DETECTED` (`ND6` Loop-Out) | `SRR11537180` (`121.9x`) | `1,105` | Unmapped raw-read `ND6` 17-mer rescue + `1,105` circular `CR` seams |
| ***Larus argentatus*** (Charadriiformes) | `MN122936.1` (GenBank) | `1CR` (`16,605 bp`) | `COLLAPSED_CR_DUP_DETECTED` (`2CR`) | `SRR20966317` (`13.0x`) | `12` | **Untouched blind `Cohort-3` discovery**: `12` back-jump seams (`16,461 -> 14,228` mid-`CYB`), matching intact `19.3-kb` `GO-2` `NW_028117347.1` |

---

## Validation Benchmark Summary

Performance of `MitoDupHunter-Avian v3.1.0` across empirical, adversarial, and untouched blind public EBI ENA cohorts ([`benchmarks/Phase_Separated_Validation_Summary.tsv`](benchmarks/Phase_Separated_Validation_Summary.tsv), [`benchmarks/Table_Cohort3_PreFrozen_Blind_Reconciliation_n16.tsv`](benchmarks/Table_Cohort3_PreFrozen_Blind_Reconciliation_n16.tsv)):

| Validation Cohort | Evaluation Regime | Evaluations (`Species`) | `MitoDupHunter-Avian v3.1.0` Accuracy (`95% CI`) |
| :--- | :--- | :---: | :---: |
| **(a) Empirical & Adversarial Suite** | Cross-individual legacy `1CR` collapses, intact `2CR`, `2.1–4.8 kb` CR VNTRs, `10x` GC wave, `3%` somatic trace, `0.15x–10.0x` linear NUMTs, `0%–8%` paralog divergence | `n = 46` (`27` spp.) | **`100.0%` (`46/46`)** (`92.3%–100%`) |
| **(b) Cohort-1 Public ENA Audit** | Public ENA / VGP / DToL assemblies including cryptic `CR1 -> CR2` loop-out `ND6` deletions and `< 15.8 kb` partial drafts | `n = 38` (`20` spp.) | **`100.0%` (`38/38`)** (`90.7%–100%`) |
| **(c) Untouched Blind ENA Audits (`Cohort-2 + Cohort-3`)** | Untouched live ENA generalization selected without tuning (`10` `Cohort-2` + `16` `Cohort-3` `>=10x` runs across `20` spp., plus `35/35` live `<10x` nucleated-blood WGS holds) | **`n = 26`** (`20` spp.; `n = 61` / `40` spp. w/ `<10x`) | **`100.0%` (`26/26` `>=10x`; `61/61` total)** (**`86.8%–100%`**) |
| **Grand Pan-Avian `>=10x` Total** | Across **67 unique bird species in 22 taxonomic orders** (`87` spp. in `26` orders including live `<10x` ENA holds) | **`n = 110`** (`67` spp.) | **`100.0%` (`110/110`)** (**`96.7%–100%`**) |
| **(d) Coverage & `<10x` Safety Sweep** | `168` subsampled WGS runs (`3x–50x`) + `35` live `<10x` ENA blood WGS runs | `n = 203` (`27` spp.) | **`109/109` `<10x` held (`74` sim + `35` live); `40/40` recall; `54/54` specificity** |

---

## Installation

### Option 1: Conda / Mamba One-Step Environment (Recommended)

Installs Python `>=3.10`, external bioinformatics binaries (`minimap2`, `blast` [`blastn`, `blastx`, `makeblastdb`], `hmmer` [`nhmmer`]), and the `mitoduphunter` CLI in a single environment:

```bash
mamba env create -f environment.yml
mamba activate mitoduphunter-avian
mitoduphunter check-deps
```

### Option 2: `pip install` into an Existing Environment

Ensure `minimap2`, `blastn`, `blastx`, `makeblastdb`, and `nhmmer` are on your `PATH` (or point `MITODUPHUNTER_BIN_DIR` to their directory), then install:

```bash
pip install .
mitoduphunter check-deps
```

### Verify Installation in `< 10 Seconds`

Run the bundled offline demo (`examples/demo_collapsed_gofd.fasta` + ~25x paired-end reads) and full `pytest` suite:

```bash
bash examples/run_demo.sh
pytest -v
```

---

## Command-Line Interface (`v3.1.0`)

`mitoduphunter` provides three subcommands:

### 1. `mitoduphunter check-deps` — Preflight Binary & Bundled Reference Diagnostic

Checks `PATH` (and optional `MITODUPHUNTER_BIN_DIR`) for required tools (`minimap2`, `blastn`, `blastx`, `makeblastdb`, `nhmmer`), optional ENA tools (`curl`, `gzip`), and verifies bundled avian reference anchors (`anchors_prot.faa`, `anchors_nucl.fna`, `avian_cr_core.hmm`, `avian_nd6_refs.fna`):

```bash
mitoduphunter check-deps
mitoduphunter check-deps --json
```

### 2. `mitoduphunter scan-reads` — Paired-End Illumina Raw-Read Audit (Local FASTQ or EBI ENA)

```bash
# (A) Audit a candidate avian mitogenome assembly using local whole-genome Illumina FASTQs
mitoduphunter scan-reads \
  --fasta candidate_mitogenome.fasta \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --prefilter-wgs \
  --order Charadriiformes \
  --sample-id Sample01_QC \
  --min-depth 10.0 \
  --threads 4 \
  --out-dir qc_output/

# (B) Audit a public GenBank / VGP / DToL accession by streaming reads directly from EBI ENA
mitoduphunter scan-reads \
  --fasta Morus_bassanus_CM062610.fasta \
  --ena-run SRR29721577 \
  --max-stream-pairs 450000 \
  --order Suliformes \
  --sample-id Morus_bassanus_CM062610 \
  --out-dir qc_output/
```

#### `scan-reads` Arguments

| Flag | Required | Default | Description |
| :--- | :---: | :---: | :--- |
| `--fasta PATH` | Yes | — | Assembled avian mitogenome FASTA to audit |
| `--out-dir DIR` | Yes | — | Output directory for JSON, TSV, junction FASTA & diagnostic PNG |
| `--r1 PATH` | One of `--r1` / `--ena-run` | `None` | Forward (or single-end) Illumina FASTQ (`.fq`, `.fastq`, `.gz`, `.bz2`) |
| `--r2 PATH` | Optional | `None` | Reverse paired-end Illumina FASTQ (recommended for outward-facing discordant pair detection) |
| `--ena-run ACC` | One of `--r1` / `--ena-run` | `""` | Stream synchronized read pairs directly from EBI ENA (`SRR*` / `ERR*` / `DRR*`) |
| `--max-stream-pairs INT` | Optional | `450000` | Maximum read pairs streamed when using `--ena-run` |
| `--prefilter-wgs` | Optional | `False` | Fast 19-mer avian mitochondrial bait pre-filter for large whole-genome shotgun FASTQs |
| `--sample-id STR` | Optional | `avian_sample` | Output filename prefix (`<sample-id>.summary.json`, etc.) |
| `--order STR` | Optional | `""` | Avian taxonomic order (e.g. `Charadriiformes`, `Suliformes`, `Strigiformes`) |
| `--min-depth FLOAT` | Optional | `10.0` | Minimum single-copy mitochondrial backbone depth (`>= 10.0x` required; **`>= 15.0x` recommended**) |
| `--threads INT` | Optional | `4` | Worker threads passed to `minimap2` |

### 3. `mitoduphunter audit-assembly` — Sequence-Only Canonical 5-Pattern Annotation (`GO-1`–`GO-5`)

Re-rotates an assembled avian mitogenome to `trnF(+)` and classifies its rearrangement-window topology into `GO-1` through `GO-5` (suitable for finished PacBio HiFi or Oxford Nanopore assemblies via `--long-read`):

```bash
mitoduphunter audit-assembly \
  --fasta finished_longread_mitogenome.fasta \
  --order Charadriiformes \
  --long-read \
  --out-json qc_output/assembly_audit.json
```

---

## Output Files & Verdict Codes (`scan-reads`)

Every `scan-reads` execution writes up to four files in `--out-dir`:
1. **`<sample-id>.summary.json`**: Complete machine-readable diagnostic report (backbone median depth & moving-window CV, GC-normalized `ND6`/`CR`/`SeamSpan` CNRs, split-read / `Clip-Bridge` / discordant-pair / `k = 21` DBG contig counts, paralogous pseudo-heteroplasmy metrics, cross-individual SNPs/indels polished, `verdict`, `predicted_true_architecture`, and `qc_warnings`).
2. **`<sample-id>.diagnostic.png`**: Publication-ready two-panel figure showing GC-normalized copy-number profile, tandem VNTR repeat masks, circular back-jump/forward-skip seam coordinates, and paralogous pseudo-heteroplasmy (`0.20–0.80` minor allele fraction).
3. **`<sample-id>.windows.tsv`**: Sliding `100-bp` window table (`bin_start`, `bin_mid`, `gc_frac`, `raw_depth`, `gc_corrected_cnr`).
4. **`<sample-id>.junction_contigs.fasta`** *(emitted when a collapsed duplication is detected)*: Consensus `Clip-Bridge` and local `k = 21` de Bruijn junction sequences spanning the collapsed seam.

### Verdict Reference

| Verdict | Meaning & Recommended Curatorial Action |
| :--- | :--- |
| `VERIFIED_SINGLE_COPY_1CR` | Complete (`>= 15.8 kb`) assembly with a single intact functional CR (`GO-1`, or already-resolved non-homologous `GO-4` `ΨCR` indicated by `predicted_true_architecture = GO4_*`) supported by uniform `~1.0x` coverage and zero circular collapse seams at `>= 10x` depth |
| `VERIFIED_UNCOLLAPSED_DUPLICATION` | Input assembly already resolves two homologous functional control regions (`GO-2` / `GO-3` / `GO-5`) and exhibits no residual secondary collapse |
| `COLLAPSED_GO_FD_DETECTED` | Hidden collapsed full-block duplication (`GO-2` / `GO-FD`: duplicated `ND6` + `CR` cassette); re-assemble with single-molecule long reads (`>= 5 kb`) |
| `COLLAPSED_GO3_SANDWICH_DETECTED` | Hidden collapsed `GO-3` (`CYB–trnT–CR1–trnP–ND6–trnE–CR2`) sandwich **or** cryptic `CR1 -> CR2` loop-out `ND6` deletion rescued from unmapped raw reads |
| `COLLAPSED_CR_DUP_DETECTED` | Hidden collapsed tandem/transposed `2CR` duplication (`GO-3` / `GO-4` / `GO-5` or `psi_CYB + 2CR` with single-copy `ND6`) |
| `SUSPECT_UNRESOLVED_DUPLICATION` | Significant `~2x` GC-normalized cassette copy-number elevation without clustered same-strand circular seams (e.g. rare inverted duplication or extreme fragmentation); inspect with long reads |
| `INCOMPLETE_PARTIAL_MITOGENOME` | Input sequence is `< 15,800 bp` or lacks `CYB`/functional `CR`; blocked from `1CR` certification |
| `INCONCLUSIVE_LOW_DEPTH` | Single-copy mitochondrial backbone depth is `< --min-depth` (`10.0x`); provide deeper shotgun WGS (`>= 10x–15x`) |

---

## Technical Scope & Known Limitations

1. **Dedicated to Class Aves (`GO-1`–`GO-5`)**: Landmark coordinates, `ND6` 17-mer rescue baits, and seam classifiers are engineered specifically around the avian `CYB – trnT – [CR1] – trnP – ND6 – trnE – [CR2] – trnF` rearrangement window. Non-avian vertebrates (e.g. squamate `trnI–trnQ–trnM` clusters or amphibian `L-H-S-D` blocks) are outside the scope of this package.
2. **Tandem / Direct-Orientation Duplications vs. Rare Inverted Duplications**: All five canonical avian mitochondrial gene orders (`GO-1` through `GO-5`) arise via tandem/direct-orientation duplication (`TDRL` / illegitimate recombination). Accordingly, split-read (`SA:Z:`), `Clip-Bridge`, and outward mate-pair seam detectors target **same-strand** circular back-jumps and forward skips. If a rare **inverted duplication** occurs, reads crossing fold-back junctions switch strands rather than forming same-strand back-jumps; `MitoDupHunter-Avian` still detects the `~2.0x` GC-normalized cassette copy-number elevation and flags the sample as **`SUSPECT_UNRESOLVED_DUPLICATION`** (`GRAY_ELEVATED_CASSETTE_WITHOUT_CLUSTERED_SEAM`) rather than falsely certifying it as `1CR`, prompting targeted long-read verification.
3. **Sequencing Library & Coverage Requirements (`>= 10x–15x` Paired-End Illumina WGS)**:
   - `scan-reads` requires standard **paired-end Illumina whole-genome shotgun** data with **`>= 10.0x`** single-copy mitochondrial backbone coverage (**`>= 15.0x` recommended** for routine production QC). Runs below `10.0x` automatically return `INCONCLUSIVE_LOW_DEPTH`.
   - Raw **Oxford Nanopore (`ONT`)**, **PacBio HiFi/CLR**, **PCR amplicon**, and **Hi-C proximity-ligation** FASTQs violate uniform shotgun insert/error assumptions and must **not** be passed to `scan-reads`. For long-read data, assemble first (requiring individual reads `>= 5–8 kb` spanning `ND5 -> rrnS` continuously) and run `mitoduphunter audit-assembly --long-read`, or cross-check the finished long-read assembly with paired Illumina WGS via `scan-reads`.
4. **Environment Customization**: Override the local BLAST/anchor cache location via `MITODUPHUNTER_CACHE_DIR=/path/to/cache` (defaults to `~/.cache/mitoduphunter_avian/`) and optional binary search path via `MITODUPHUNTER_BIN_DIR=/path/to/bin`.

---

## License & Citation

Released under the [MIT License](LICENSE) (`Copyright (c) 2026 Kazuya Nagai`). See [`CITATION.cff`](CITATION.cff) for BibTeX/CFF citation metadata.
