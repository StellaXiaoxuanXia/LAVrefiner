# LAVrefiner example data

Follow the [Quick Start](../README.md#quick-start) from the repository root. All sequences and genotypes in this folder are synthetic. No participant data or external reference sequence was used.

## Inputs

- `test.fasta` is an 800 bp artificial contig named `1`. The reference was generated from a seeded sequence with fixed teaching examples at the positions below.
- `test.vcf.gz` contains 19 hand-designed biallelic records for eight fictional diploid samples. S1–S4 have phased genotypes with phase sets (PS). S5–S8 have unphased genotypes.
- `test.TR.vcf.gz` is a minimal two-locus annotation using the TRCompDB `END` and `RU` fields. Its coordinates are 1-based and inclusive. The repeat units (RU) are `CAG` at 401–418 and `ACGTACGA,TTGCCTGG` at 501–532.
- The FASTA and both VCFs have matching indexes. The first TR-aware run may also create a local `.memory_index.v4.pkl` cache beside the annotation file.

## What to look for

| Input POS | Example | Expected v0.4.0 result |
| --- | --- | --- |
| 100, 106 | Two overlapping deletions | Three rLAVs cover bases 101–106, 107–112 and 113–118. |
| 200 | Three insertions and a SNP | The insertions form one group with three rLAVs. The SNP goes to `SNP.vcf`. |
| 300, 306 | An insertion inside a deletion | The deletion remains one rLAV spanning 301–312. The insertion is a second rLAV. |
| 400 | Loss of one CAG or gain of one or two CAGs | Three rLAVs. Two insertion columns have the same allele sequence but different source rows in D. |
| 500 | Loss or gain of repeat units at the two-motif locus | Three rLAVs. The two inserted motifs have distinct support. |
| 600, 650, 700, 750 | Four isolated LAVs | Four records in `nLAV.vcf`. |
| 780 | Isolated SNP | Second record in `SNP.vcf`. |

The overlap percentage is 13/17 = 76.47%. The two SNPs are excluded from the denominator. Each mode writes 14 rLAVs, five groups and five sets of D, X and T matrices. With the TR database, groups 4 and 5 have `_aligned.tr` files. Their rLAVs carry `TR_TYPE=STR;RL=3` and `TR_TYPE=VNTR;RL=8`, respectively.

### Check a phased genotype

Open `test_TR/matrix_results/Group_1_1_100_D_matrix.csv`. The first row represents `DEL_A` and the second represents `DEL_B`.

```text
             rLAV1  rLAV2  rLAV3
DEL_A          1      1      0
DEL_B          0      1      1
S4 genotype   1|0    1|1    0|1
S4 dosage      1      2      1
```

S4 carries the deletions on opposite haplotypes in the same phase set. Both copies of the shared segment are deleted. Check S4 in `test_TR/rLAV.vcf` and the matching T matrix.

### Check the dosage tables

The Quick Start uses `test_TR/oLAV.vcf` because all six input records affecting these repeats occur in overlapping groups. The four isolated LAVs lie outside both repeats. On other data, include all relevant LAVs once, including isolated variants.

Signed changes relative to the reference appear in `test_dosage/test.copy_number_exact.tsv` and `test_dosage/test.motif_dosage_exact.tsv`.

```text
                        S1  S2  S3  S4  S5  S6  S7  S8
401–418  copy number    -1   1   2   0   1  -1  -2   0
501–532  copy number    -1   1   2   0   1  -1  -2   0
401–418  CAG            -1   1   2   0   1  -1  -2   0
501–532  ACGTACGA       -1   1   1   0   1  -1  -2   0
501–532  TTGCCTGG        0   0   1   0   0   0   0   0
```

At the second locus, S3 gains one copy of each 8 bp motif, for a total change of +2. S4 loses and gains one copy of the first motif on opposite haplotypes, for a net change of zero.
