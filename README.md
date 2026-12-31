# LAVrefiner

> **Reproducing the published results**\
> To reproduce the LAVrefiner analyses in [Xia et al., *Genome Research* (2026)](https://doi.org/10.1101/gr.282617.126), please use [`manuscript-v0.3.0`](https://github.com/StellaXiaoxuanXia/LAVrefiner/tree/manuscript-v0.3.0).

**Current version** [v0.4.0](https://github.com/StellaXiaoxuanXia/LAVrefiner/releases/tag/v0.4.0) · [Quick Start](#quick-start) · [Example data](test/README.md) · [Changelog](CHANGELOG.md) · [Warnings and troubleshooting](docs/warnings.md)

## Introduction

**LAVrefiner** is a Python-based tool for processing length-altering variants (LAVs), including indels and structural variants (SVs). It uses sequence alignment, window scanning and merging to resolve overlapping deletions (`DEL`) and insertions (`INS`) into refined LAVs (rLAVs) in VCF v4.2 format.

LAVrefiner refines overlapping LAVs (oLAVs) in groups and retains non-overlapping LAVs (nLAVs) unchanged. For downstream analyses, use the rLAVs together with the nLAVs.

<p align="center">
<img src="https://github.com/user-attachments/assets/c89a0282-7681-4ef9-8a3f-3c99503ba67b" width="700" alt="Four overlapping LAVs give five rLAVs. Two non-overlapping LAVs are retained. The D matrix links the original and refined variants.">
</p>

In this example, the incidence matrix D maps the original genotypes X to the refined genotypes T. For missing or conflicting genotypes, see [Genotypes and matrices](#genotypes-and-matrices).

LAVrefiner also supports alignment within tandem repeats (TRs), quality control (QC) and TR motif dosage calculation.

<details>
<summary>Module overview</summary>

The first three modules form the refinement workflow. The `dosage` command runs independently.

<p align="center">
<img src="https://github.com/user-attachments/assets/f9e07aa6-d81c-46e1-bfc7-2fb8e5c81765" width="800" alt="VCF processing, alignment and rLAV genotyping, with a separate module for TR copy number calculation.">
</p>

</details>

---

## Quick Start

Choose **one** installation method. If you already have Python 3.12 or later, use **pip**. To create a separate Python environment, use **Conda**. Both methods install LAVrefiner v0.4.0 with MAFFT 7.526 included.

### Option 1. Install with pip

Run the command for your platform in your Python environment. You can install directly from [GitHub Releases](https://github.com/StellaXiaoxuanXia/LAVrefiner/releases/tag/v0.4.0) without Conda or Git.

**Linux x86-64** (glibc 2.17 or later)

```bash
python -m pip install "https://github.com/StellaXiaoxuanXia/LAVrefiner/releases/download/v0.4.0/\
lavrefiner-0.4.0-py3-none-manylinux_2_17_x86_64.whl\
#sha256=c742b872a20965cb2e6f170a66529e9f554491f8ce78d8a1a07ff1752d3092d8"
```

**macOS 12 or later** (Apple Silicon or Intel)

```bash
python -m pip install "https://github.com/StellaXiaoxuanXia/LAVrefiner/releases/download/v0.4.0/\
lavrefiner-0.4.0-py3-none-macosx_12_0_universal2.whl\
#sha256=54314d07b95c17cff97589ceb64efeb4d919a897c5480bb067de87de6cc37c46"
```

If you have an earlier build of v0.4.0, add `--force-reinstall` after `pip install`. Otherwise, pip may skip the installation.

### Option 2. Install with Conda

Choose the block for your platform. Each environment file creates a Python 3.12 environment named `lavrefiner` and runs pip to install the matching wheel and its dependencies. If you already have the YAML file, skip the download.

**Linux x86-64**

```bash
curl -fsSLO https://raw.githubusercontent.com/StellaXiaoxuanXia/LAVrefiner/main/environment-linux.yml
conda env create -f environment-linux.yml
conda activate lavrefiner
```

**macOS**

```bash
curl -fsSLO https://raw.githubusercontent.com/StellaXiaoxuanXia/LAVrefiner/main/environment-macos.yml
conda env create -f environment-macos.yml
conda activate lavrefiner
```

If `lavrefiner` already exists, add `-n lavrefiner-example` to the create command and activate `lavrefiner-example` instead.

<details>
<summary>Option 3. Install from source (for development)</summary>

Use a fresh Python ≥ 3.12 environment with [MAFFT](https://mafft.cbrc.jp/alignment/software/) ≥ 7.526 on `PATH`. Source installations use an external MAFFT.

```bash
git clone --depth 1 --branch main https://github.com/StellaXiaoxuanXia/LAVrefiner.git
cd LAVrefiner
python -m pip install .
```

See [building and checking the bundled wheels](docs/mafft.md) for details.

</details>

### Check the installation

```bash
lavrefiner --version
```

Look for `Version 0.4.0`. On a cluster, you can also call `/path/to/env/bin/lavrefiner` directly. To use a different MAFFT executable, pass `--mafft /path/to/mafft` to `align` or `run-all`. Keep the [MAFFT notices](docs/MAFFT-NOTICES.txt) with the wheels when redistributing them.

### Download the example data

The [synthetic example](test/README.md) includes a reference FASTA, a VCF with eight samples and a small tandem repeat database. If you already have the repository, run the example from its root. Otherwise, choose one of the following commands.

**With Git** — download the repository and enter its root directory.

```bash
git clone --depth 1 --branch main https://github.com/StellaXiaoxuanXia/LAVrefiner.git
cd LAVrefiner
```

**With curl** — download only the six input files into a new `test/` directory.

```bash
(
  set -e
  base=https://raw.githubusercontent.com/StellaXiaoxuanXia/LAVrefiner/main/test
  mkdir test
  for f in test.fasta test.fasta.fai test.vcf.gz test.vcf.gz.csi test.TR.vcf.gz test.TR.vcf.gz.tbi; do
    curl -fsSL "$base/$f" -o "test/$f"
  done
)
```

### Run the example

Run the commands below from the directory containing `test/`. Use a fresh output directory for each run.

**1. Standard alignment**

```bash
lavrefiner run-all --vcf test/test.vcf.gz --ref test/test.fasta \
  --out test_standard --write-matrix YES --threads 2
```

**2. TR-aware alignment** with the supplied repeat annotations

```bash
lavrefiner run-all --vcf test/test.vcf.gz --ref test/test.fasta \
  --tr-vcf test/test.TR.vcf.gz --out test_TR --write-matrix YES --threads 2
```

**3. Copy number and motif dosage**

In this example, all variants at the two TR loci are in `test_TR/oLAV.vcf`. The two SNPs were separated in step 2. For other datasets, include any non-overlapping LAVs at the loci of interest. See [Dosage Calculation](#dosage-calculation-optional).

```bash
lavrefiner dosage --vcf test_TR/oLAV.vcf --tr-vcf test/test.TR.vcf.gz \
  --out test_dosage --prefix test --threads 2
```

### Expected results

| Output | What to check |
| --- | --- |
| `test_standard/` and `test_TR/` | 13 of 17 LAVs overlap (76.47%). Five groups yield 14 rLAVs. Four nLAVs and two SNPs are saved separately. Each group has D, X and T matrices. |
| `test_TR/alignment_results/` | Two `_aligned.tr` files describe the short repeat and the longer, two-motif repeat. |
| `test_dosage/` | `test.copy_number_exact.tsv` has two data rows and `test.motif_dosage_exact.tsv` has three. |

The two modes give the same rLAV count in this example. The TR-aware run adds repeat annotations. See the [worked example](test/README.md) to check the genotypes and dosage values by hand.

---

## Input

* **VCF** — Supply a sorted, bgzip-compressed Variant Call Format file (`.vcf.gz`) with a `.tbi` or `.csi` index. Normalize and left-align the variants, and split multiallelic records into biallelic records before refinement (e.g., with `bcftools norm`). Sequence construction uses the first ALT allele.
* **Reference FASTA** — Use the same assembly as the VCF and TR database. Names can differ by one lowercase `chr` prefix across files (e.g., `chr22` and `22`). Within each file use one spelling per contig. X, Y and scaffold names are supported. X and 23 remain distinct.
* **Genotypes (GT)** — Use diploid calls for genotype projection. Both phased (`1|0`) and unphased (`0/1`) calls are supported. Keep the phase set (`PS`) field when available. We recommend QC of the input genotypes because missing calls can propagate to the rLAVs.
* **TR database** — For TR-aware alignment or motif dosage, use the [TRCompDB](https://zenodo.org/records/13263615) VCF matching your reference assembly. We recommend the `oriMotifs` file for its broader selection of motifs. Supply the local path with `--tr-vcf`.

Use explicit sequence alleles for insertions. A symbolic `<INS>` is rejected even when flanking sequence tags are present. They do not uniquely specify the full insertion. With a reference FASTA, refinement checks the bounds and REF of every record, ignoring letter case. By default, output VCFs omit the `chr` prefix. Use `--chrom-style keep` with `run-all` or `process-vcf` to retain the input names. Standalone QC and dosage keep their input names. Genotype projection remains diploid, including on X and Y.

Complex LAVs are retained in `nLAV.vcf` without refinement. These include records where the reference allele (REF) and alternative allele (ALT) start with different bases or both exceed 1 bp.

### Checking groups before alignment

Use `stats` or `process-vcf` to preview groups containing insertions of at least 50,000 bp. All groups run by default. To skip a group, pass its exact ID from the log to `run-all` or `align`, for example `--exclude Group_22_3_100`. Repeat the option for additional groups. In staged runs, `make-rlav` reads `excluded_groups.json` from the output directory.

**Exclusion applies to the whole group**, including overlapping deletions. The log gives the retained source rows in `oLAV.vcf`. These variants have no alignment, rLAV or matrices, so combining nLAV and rLAV omits them. Other group IDs stay unchanged.

Use `--phase-qc` with `process-vcf` or `run-all` for an additional scan of input phase conflicts, including excluded groups. See [input checks](docs/warnings.md#input-checks).

### VCF Example

These two synthetic records illustrate a deletion and an insertion at the same position. Both use `C` at position 100 as the anchor.

```vcf
##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1	Sample2
1	100	DEL_A	CAGT	C	.	PASS	.	GT:PS	1|0:9	0/1:.
1	100	INS_B	C	CTT	.	PASS	.	GT:PS	0|1:9	0/0:.
```

For grouping, the deletion spans positions 100–103 and the insertion is anchored at 100, so they belong to one group. Only bases 101–103 are deleted. A TR ending at 100 therefore does not overlap the deleted bases when QC supplies missing TR annotations.

---

## Commands and Examples

| Command | Function |
| --- | --- |
| `stats` | Summarize the input variants and overlapping groups without alignment. |
| `run-all` | Run `process-vcf`, `align` and `make-rlav` in one command. |
| `process-vcf` | Separate overlapping LAVs, non-overlapping LAVs and single-nucleotide polymorphisms (SNPs). |
| `align` | Prepare the sequences and align each group, optionally using TR annotations. |
| `make-rlav` | Define rLAVs from the alignments and project the genotypes. |
| `QC` | Filter variants by TR annotations and sequence properties. |
| `dosage` | Calculate TR copy number and motif dosage changes. |

### Common Options

| Option | Description |
| --- | --- |
| `--vcf` | Input VCF. |
| `--ref` | Reference FASTA. Required for `run-all`, `align` and `make-rlav`. Also required by `process-vcf` for symbolic `<DEL>` records. |
| `--out` | Output directory. |
| `--threads` | Number of threads (default 10 for refinement and 1 for `dosage`). |
| `--write-matrix` | Set to `YES` on `run-all` or `make-rlav` to write X and T (default `NO`). |
| `--tr-vcf` | TRCompDB VCF. Enables TR-aware alignment or QC annotation. Required for `dosage`. |
| `--mafft` | MAFFT executable path or command name for `align` or `run-all`. |

### Check overlap statistics

Use sequence-resolved alleles for `stats`. This command does not take a reference FASTA to resolve symbolic deletions.

```bash
lavrefiner stats --vcf test/test.vcf.gz --out stats_out
```

The overlap percentage is the number of input records in overlapping LAV groups divided by the number of non-SNP records.

### Example Workflow

Use [`run-all`](#run-the-example) or run the following three steps separately. These three commands use standard alignment. For TR-aware alignment, add `--tr-vcf test/test.TR.vcf.gz` to `align` and use a new output directory throughout.

#### Step 1. Process VCF

```bash
lavrefiner process-vcf --vcf test/test.vcf.gz --ref test/test.fasta --out step_out --threads 2
```

#### Step 2. Align

```bash
lavrefiner align --vcf test/test.vcf.gz --ref test/test.fasta --out step_out --threads 2
```

#### Step 3. Define rLAVs

```bash
lavrefiner make-rlav --vcf test/test.vcf.gz --ref test/test.fasta --out step_out --threads 2 --write-matrix YES
```

### Quality Control (optional)

The following example selects the six TR records in the TR-aware run and writes `test_QC/filtered_rLAV.QC.vcf`.

```bash
lavrefiner QC --vcf test_TR/rLAV.vcf --out test_QC --prefix filtered_rLAV \
  --tr-vcf test/test.TR.vcf.gz --extract TR --tr-div 0.1 --min-rl 2
```

* `--tr-div 0.1` excludes records with an existing `TR_DIV` of 0.1 or higher. The database lookup supplements missing `TR_TYPE` or `RL` annotations and does not calculate `TR_DIV`.
* When supplementing TR annotations, QC checks the base at `POS` for a SNP, both flanks for an insertion, and the deleted bases for an anchored deletion.
* `--min-rl` and `--max-rl` filter by repeat unit length (`RL`) in base pairs when available.
* `--exclude` and `--extract` accept `STR`, `VNTR` or `TR`. Use `TR` for both short tandem repeats and variable number tandem repeats.
* `--exclude-homopoly` removes variants where REF and ALT consist of the same single nucleotide repeated one or more times.

### Dosage Calculation (optional)

Run `dosage` separately on a sequence-resolved VCF containing all LAVs of interest in TR regions. Supply your own `input.LAV.vcf.gz` and TRCompDB VCF. Use one representation per allele. Including both an oLAV and its corresponding rLAVs would double count the same event.

Split multiallelic records before running `dosage`. The command skips SNPs and reports their count once. An insertion or deletion at the same position is still processed. A missing SNP genotype does not make the dosage missing.

`dosage` requires explicit REF and ALT sequences. It rejects symbolic alleles such as `<DEL>` and `<INS>`, spanning deletions (`*`) and breakends. For example, `GCAGCAG` → `G` deletes two `CAG` repeat units after the anchor `G`. A heterozygote therefore loses two copies. Refinement with `run-all --ref` still accepts `<DEL>` with a valid end coordinate.

```bash
lavrefiner dosage --vcf input.LAV.vcf.gz --tr-vcf TRCompDB.vcf.gz \
  --out dosage_out --prefix TR_dosage --threads 10
```

For a sequence-resolved complex replacement whose REF lies entirely inside the selected TR, the copy-number change per ALT is `round((len(ALT) - len(REF)) / RL)`. Here RL is the length of the first listed repeat unit. Python rounds half-integers to the nearest even integer. For example, `TTT → GCAGCA` at RL = 3 adds one copy per ALT. Motif counts are calculated separately and need not sum to this length-based change.

The two output tables, `*.copy_number_exact.tsv` and `*.motif_dosage_exact.tsv`, report signed changes relative to the reference. Missing values are written as `NA`. Rows with only zeros or missing values are omitted.

---

## Output Structure

### Main Directory

| File/Directory | Description |
| --- | --- |
| `rLAV.vcf` | Refined LAVs from overlapping groups. |
| `nLAV.vcf` | Non-overlapping LAVs and records passed through without refinement, including inversions and complex alleles. |
| `oLAV.vcf` | Original records in overlapping groups, including repeated records. |
| `SNP.vcf` | SNP records in input order, written when present. |
| `contig_map.tsv` | VCF dictionary order, input names, group tokens, output names and FASTA matches. Numeric names up to 64 digits, X, Y, M and MT retain their tokens. Scaffolds use C followed by their dictionary rank. |
| `phase_qc.json` | Aggregate source-pair and group counts with `--phase-qc`. |
| `rLAV_meta.csv` | rLAV metadata including 1-based inclusive alignment ranges. See the [poly-INS example](#reading-multiple-insertions-at-one-breakpoint-poly-ins). |
| `alignment_results/` | Aligned sequences for each group and TR annotations where applicable. |
| `matrix_results/` | D for each group, plus X and T when requested. |
| `*.log` | Command logs, including `run-all.log` for the complete pipeline. |
| `pipeline_error.log` | [Detailed warnings](docs/warnings.md) and errors, created when needed. |
| `alignment_error_logs/` | MAFFT error logs, if any. |

SNP counts appear in the console and main log. A run with no overlapping groups writes a header-only `rLAV.vcf` and no group matrices, even with `--write-matrix YES`.

<details>
<summary>Example summary from a synthetic run</summary>

```text
Total variants:               7
INV count:                    0
nLAV count:                   1
Excluded SNP count:           3
Overlapping LAVs:             3
Overlapping LAVs percentage:  75.00%
Total variant groups:         1
Final rLAV count:             2
Mode:                         Standard
```

Three of the four non-SNP records belong to an overlapping group, giving an overlap of 75%.

</details>

### `alignment_results/`

| File | Description |
| --- | --- |
| `Group_*_aligned.fasta` | Aligned sequences for the group. |
| `Group_*_aligned.tr` | TR layout, when available. |
| `Group_*_input_sliced_<i>.fasta` | Input sequences for insertion slice `i`, when required. |
| `Group_*_aligned_sliced_<i>.fasta` | Corresponding aligned slice. |

### Genotypes and matrices

Each group has its own files in `matrix_results/`. The columns of X and T follow the sample order in the input VCF.

| File | Rows | Columns | Values |
| --- | --- | --- | --- |
| `Group_*_D_matrix.csv` | oLAVs | rLAVs | 1 if the oLAV contributes to the rLAV, otherwise 0 |
| `Group_*_X_matrix.csv` | oLAVs | Samples | Original ALT dosage |
| `Group_*_T_matrix.csv` | rLAVs | Samples | Final ALT dosage in `rLAV.vcf` |

For each sample and rLAV, only sources with D = 1 contribute. LAVrefiner preserves phase when the contributing calls have a common orientation. Calls with different phase sets are combined by dosage. If an rLAV row includes an explicit PS for any sample, calls with only implicit phase on that row are written as unphased.

* A missing or unsupported contributing genotype, or an ALT dosage above 1 on the same haplotype within a comparable phase block, gives `./.` and T = −999 for that cell.
* Otherwise, a diploid total above 2 is capped at `1/1` and T = 2.

D and X alone do not contain the phase information needed to reconstruct T. See [Warnings and troubleshooting](docs/warnings.md) for examples with and without PS and for tracing `source_rows` in `pipeline_error.log`.

### Reading multiple insertions at one breakpoint (poly-INS)

For the original allele, read the source record in `oLAV.vcf`. In TR mode, fuzzy motif matching may change bases and length. The alignment ranges trace the normalized sequence. To trace how the rLAVs represent it, use the D matrix and `ALN_RANGE` in `rLAV_meta.csv` from the same run. Each rLAV ID identifies a matrix column. One column can combine several separated stretches of the alignment when they have the same source support.

In this synthetic example, two records insert bases after the same anchor `C` at position 100 on chromosome 20. The first alignment column contains the anchor. A dash marks a gap.

```text
            123456789012
REF         C-----------
INS_A       C---AGTTAAGT
INS_B       CAGTTGCCAAGT
```

The D row for `INS_A` is `[0, 1, 1]`, so use rLAV2 and rLAV3. Remove the leading anchor from each ALT, then split the remaining bases by the lengths of its inclusive alignment ranges.

| D column | VCF ALT | ALN_RANGE | Bases in each range |
| --- | --- | --- | --- |
| rLAV2 | `CATT` | `5-5`, `7-8` | `A`, `TT` |
| rLAV3 | `CGAAGT` | `6-6`, `9-12` | `G`, `AAGT` |

Reading the pieces in alignment order gives `A` + `G` + `TT` + `AAGT` = **`AGTTAAGT`**, matching the original insertion. Simply joining the two columns in ID order gives `ATTGAAGT`, which puts the `G` in the wrong place.

---

## Extended example

[LAVrefiner_demo](https://github.com/StellaXiaoxuanXia/LAVrefiner_demo) covers copy number calculation, genetic relationship matrix (GRM) construction and heritability estimation. Use demo v2 with LAVrefiner v0.4.0 or [demo v1](https://github.com/StellaXiaoxuanXia/LAVrefiner_demo/releases/tag/v1) with v0.3.1. Compare your results with the `EXPECTED_OUTPUT.md` included in the same [demo package](https://github.com/StellaXiaoxuanXia/LAVrefiner_demo/releases/tag/v2).

---

## Citation

If you use LAVrefiner, please cite the following paper.

Xia X., Wu J., Gao Z. *et al.* (2026).
[Refining indel–trait and structural variant–trait associations with LAVrefiner](https://doi.org/10.1101/gr.282617.126).
*Genome Research* **36**, 2539–2553.

## Support

If you encounter issues, please [open an issue on GitHub](https://github.com/StellaXiaoxuanXia/LAVrefiner/issues) or contact the authors.

* [fenglostmet@tju.edu.cn](mailto:fenglostmet@tju.edu.cn)
* [xia_xiaoxuan@outlook.com](mailto:xia_xiaoxuan@outlook.com)
