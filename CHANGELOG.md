# LAVrefiner changelog

## 0.4.0

Changes since [v0.3.1](https://github.com/StellaXiaoxuanXia/LAVrefiner/tree/v0.3.1).

### Variant refinement

- Updated overlap detection and variant grouping to include the deletion anchor.
- Improved reconstruction of continuous deletions across insertion breakpoints.
- Added reference sequence and coordinate checks when a FASTA is supplied.
- Support chromosome aliases and scaffold names. See [input conventions](README.md#input).
- Added long-insertion notices and optional whole-group exclusion.

### Tandem repeat handling

- Updated boundary checks for tandem repeat (TR) annotation and copy-number estimation.
- `dosage` skips SNPs and writes only the exact copy-number and motif dosage tables. Any `*_biallelic.vcf` files from earlier runs are left untouched.
- For complex replacements fully contained in a TR, copy-number changes now use the net difference in allele length.
- `dosage` requires explicit REF and ALT sequences. If an earlier run included symbolic alleles, recompute copy numbers using sequence-resolved variants.

### Genotype projection

- Added optional input phase checks and warnings for absent GT fields. Dosage requires sample columns.

- Preserve phase when contributing genotypes have a common phase orientation.
- Mark same-haplotype conflicts as missing and cap other complete diploid dosages above two. The T matrix reports the final VCF dosage. See [genotype warnings](docs/warnings.md) for examples and instructions for tracing source records.

### Performance and installation

- Improved VCF processing for large cohorts.
- Python 3.12 or later is required. Linux x86-64 and macOS universal2 wheels include MAFFT 7.526. Use [`--mafft`](docs/mafft.md) to select another executable.

### Compatibility

Grouping, rLAV identifiers, genotypes and repeat copy numbers may differ from v0.3.1. Regenerate the VCF and matrices together in a fresh directory before rerunning downstream analyses. Compare variants across versions by source record and allele.
