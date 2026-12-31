# Interpreting genotype warnings

Each count represents sample × rLAV cells. The console and main log report only actions taken. If both masking and capping occur, they share one warning and a link to `pipeline_error.log`. If neither occurs, no genotype warning is printed. Warnings can occur in a successful run. If the command failed, resolve the error and rerun before using any partial output.

- **Set to missing** means ALT dosage exceeded 1 on a single haplotype. The affected genotype is written as `./.` with T = −999.
- **Capped at 2** means the diploid ALT total exceeded 2 and the phase information could not establish a same-haplotype conflict. The affected genotype is written as `1/1` with T = 2.

## Two overlapping deletions

DEL A deletes 101–112. DEL B deletes 107–118. The overlap produces three columns.

```text
Deleted bases       101–106       107–112       113–118
D for DEL A            1             1             0
D for DEL B            0             1             1
Same PS, both 1|0     1|0           ./.           1|0
T                       1          -999             1
```

A group can contain both DEL and INS without any conflict. Each column is evaluated separately. For the shared column above, the following outcomes apply.

| Input calls | Condition | Output GT | T | Detail code |
| --- | --- | --- | ---: | --- |
| 1\|0 and 1\|0 | Same PS | ./. | −999 | PHASE_CONFLICT |
| 1\|0 and 0\|1 | Same PS | 1\|1 | 2 | — |
| 1\|0 and 1\|0 | Different PS | 1/1 | 2 | — |
| 0/1 and 1/1 | Unphased | 1/1 | 2 | DOSAGE_CAPPED |
| 1\|1 and 1\|0 | Same PS | ./. | −999 | PHASE_CONFLICT |
| ./. and 0/1 | Missing input | ./. | −999 | — |

A missing contributing call takes precedence. Next, two ALT copies assigned to the same haplotype in a comparable block are masked, even if a third copy is present. Remaining complete totals above two are capped. T records the final VCF dosage. D and X alone lack the phase information needed to reconstruct T.

## Phase sets

Compare phased calls within one sample and chromosome. Equal integer PS values identify a shared block. When FORMAT omits PS, phased calls without that field use one implicit block. A present but missing PS value (`PS=.`), invalid PS, mixed implicit and explicit blocks, or different PS values provide no common orientation. A reference-only contribution cannot reverse the direction of an ALT. When a VCF row must carry explicit PS for some samples, any implicit-only calls on that row fall back to unphased dosage.

## Locating the sources

```text
[PHASE_CONFLICT] group=Group_1_1_100 rLAV=Group_1_1_100_rLAV2 source_rows=2,3 raw_dosage=2 affected_cells=2
```

- `source_rows` lists the original input records with D=1. The first data row after the VCF header is 1. The list includes all contributing rows for the column. It does not identify which source call is wrong.
- For `PHASE_CONFLICT`, compare source GT, PS, allele representations and any available supporting evidence. Only the conflicting cell is masked. Other samples and unshared columns retain their own results.
- For `DOSAGE_CAPPED`, inspect the original calls for duplicate representations, overlapping alleles or genotype inconsistencies before downstream QC. The reported raw dosage is the sum before capping.
- For `Group_1_1_100_rLAV2` in the example above, find column `rLAV2` in the D matrix for `Group_1_1_100` and row `rLAV2` in its T matrix if requested. Look up the contributing GT and PS in the input VCF or `oLAV.vcf`.

## Input checks

| Code | What to check |
| --- | --- |
| `CONTIG_LENGTH` | The declared length differs from the FASTA. Check assembly and export history. With a reference, local bounds and REF must still pass. Output contig headers use verified lengths for observed contigs. |
| `END_INFERRED` | END precedes POS. Check the logged inferred endpoint against REF or SVLEN. Source VCF rows retain the original INFO. An unresolved span stops processing. |
| `NO_GT_FIELD` | Inspect FORMAT on the listed rows. A missing GT field yields missing calls. Individual `./.` calls alone do not trigger this warning. Sites-only inputs support structural refinement but cannot be used for dosage. |
| `LONG_INS` | Check the job time limit before alignment. All groups run unless you [exclude a group](../README.md#checking-groups-before-alignment). |
| `INPUT_PHASE` | Review the source rows, GT and PS. A same-side signal alone does not change a call. Masking depends on which sources contribute to the same rLAV. |

With `--phase-qc`, LAVrefiner checks overlapping deleted bases, insertions at the same breakpoint, and insertions strictly inside a deletion. An insertion touching only a deletion endpoint is ignored. In `phase_qc.json`, `risk_group_samples` counts each sample once per affected group. Its denominator is `comparable_group_samples`. Pair counts can include the same sample more than once per group. The extra scan reads one group at a time and does not change VCF or matrix values.
