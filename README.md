# LAVrefiner

This branch provides a reconstruction of **LAVrefiner v0.3.0**, the version used in [Xia et al., *Genome Research* (2026)](https://doi.org/10.1101/gr.282617.126).

Run the following steps in one Bash session from a fresh checkout on Linux x86_64.

## Step 1. Set up the environment

Add BCFtools 1.21 with `+setGT`, bgzip 1.21, BEDTools 2.31.1, PLINK 1.9.0-b.7.7 (22 Oct 2024), GNU awk, gzip and cmp to `PATH`.

```bash
conda env create -f reproduction/environment.yml
conda activate lavrefiner-paper-compat
set -euo pipefail
umask 077
mkdir -p reproduction/bin_linux_x86_64
ln -s "$(command -v plink)" reproduction/bin_linux_x86_64/plink
```

## Step 2. Run whole-genome QC

Place the unphased CHM13 lenient VCF and its `.tbi` from [PanGenie](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Genotyping_1kGP/PanGenie-genotypes/1.0/20240716_PanGenie-genotypes_MANIFEST.txt) and the sample metadata table from [MAGE v1.0](https://zenodo.org/records/10535719) in `/data`. Set `INPUT` to the absolute path of that directory.

```bash
INPUT=/data
DATA="$PWD/02_data/01_human_chm13"
python -B reproduction/upstream_qc/run_qc.py --mode full \
  --vcf "$INPUT/pangenie_chm13_all_decomposed_lenient.vcf.gz" \
  --mage "$INPUT/sample.metadata.MAGE.v1.0.txt" --out "$DATA"
```

For the 731 study participants, expect `InDel_QCed.vcf.gz` (1,883,585 records) and `LAV_STR_masked.vcf.gz` (724,073 records) in `$DATA/05_rSV/`.

## Step 3. Refine LAVs and build the GRMs

Place the CHM13 v2.0 FASTA (contigs `1`–`22`), its `.fai` and the [TRCompDB original-motif VCF](https://zenodo.org/records/13263615) in `$INPUT` using the names below.

```bash
REF="$INPUT/chm13v2.0_chr1_22_renamed.fasta"
ln -s "$REF" "$REF.fai" "$DATA/"
mkdir -p "$DATA/06_TRCompDB"
ln -s "$INPUT/TRCompDB.oriMotifs.T2T-CHM13.vcf.gz" "$DATA/06_TRCompDB/"
OUT="$PWD/results-manuscript-v0.3.0"
unset PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -B reproduction/qc_to_grm/run_pipeline.py \
  --config reproduction/qc_to_grm/paper_inputs.json \
  --out "$OUT" --threads 20
```

Check `$OUT/summary.json` and `$OUT/COMPLETE.json`. The study retained 224,708 rLAVs and generated 13 GRMs. For downstream analyses, see [rLAV_research_pipeline](https://github.com/StellaXiaoxuanXia/rLAV_research_pipeline/tree/4c5a54bbe1661e1d7fb3f57f95bc9b4474346de1).
