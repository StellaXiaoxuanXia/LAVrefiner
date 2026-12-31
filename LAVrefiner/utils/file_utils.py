import pysam
import logging
import click
from ..contigs import alias_index, strip_chr


def abort_vcf_read(error):
    logging.getLogger().error(f"Failed to open or parse VCF file: {error}")
    raise click.Abort() from error


def check_vcf_vs_fasta(vcf_path: str, ref_path: str):
    """Standalone check for callers that do not already read the VCF."""
    try:
        with pysam.VariantFile(vcf_path) as vcf:
            vcf_chroms = set(rec.chrom for rec in vcf.fetch())
    except Exception as e:
        abort_vcf_read(e)
    check_chromosomes(vcf_chroms, ref_path)


def check_chromosomes(vcf_chroms, ref_path: str):
    """Compare observed record chromosomes, including pass-through records."""
    logger = logging.getLogger()
    if not vcf_chroms:
        logger.warning("No variants found in VCF. Skipping chromosome consistency check.")
        return

    try:
        with pysam.FastaFile(ref_path) as ref:
            ref_chroms = set(ref.references)
    except Exception as e:
        logger.error(f"Failed to open reference FASTA file: {e}")
        raise click.Abort()

    # STEP 5: Compare with VCF to make sure that matches
    references = alias_index(ref_chroms, "FASTA")
    missing = sorted(chrom for chrom in vcf_chroms if strip_chr(chrom) not in references)
    if missing:
        logger.error("The following chromosomes are present in the VCF but missing from the reference FASTA:")
        for chrom in missing:
            logger.error(f"  - {chrom} (expected '> {chrom}' in FASTA)")

        logger.error("Chromosomes available in the reference FASTA:")
        for ref_name in sorted(ref_chroms):
            logger.error(f"  > {ref_name}")

        logger.error("Aborting due to inconsistent chromosome naming between VCF and reference FASTA.")
        raise click.Abort()
