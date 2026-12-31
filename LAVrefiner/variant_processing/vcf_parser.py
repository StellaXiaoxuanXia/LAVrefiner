import os
import pysam
import click
from tqdm import tqdm
from dataclasses import dataclass, field
from ..exceptions import InputError
from .parallel_vcf import parallel_records
from ..utils.file_utils import abort_vcf_read, check_chromosomes
from typing import Dict, List, Tuple
from ..utils.logging_utils import get_logger, log_tqdm_summary


logger = get_logger(__name__)


@dataclass
class Variant:
    chrom: str
    start: int
    end: int
    ref: str
    alt: List[str]
    # 1-based record number excluding headers, plus its byte/BGZF virtual offset.
    # Alleles can be identical between rows or expanded from a symbolic ALT.
    source_row: int = field(default=0, compare=False, repr=False)
    _offset: int = field(default=0, compare=False, repr=False)


class VariantGroup:
    def __init__(self, chrom: str):
        self.chrom = chrom
        self.variants = []
        self.start = float('inf')
        self.end = 0
        self.m_start = float('inf') 
        self.m_end = 0       
         
    def add_variant(self, variant: Variant):
        self.variants.append(variant)
        self.start = min(self.start, variant.start)
        self.end = max(self.end, variant.end)
        self.m_start = self.start
        self.m_end = self.end

    def overlaps(self, variant: Variant) -> bool:
        # Paper grouping includes the anchor: DEL [POS, END], INS [POS, POS].
        # The deleted bases [POS+1, END] are used separately for TR annotation.
        return (self.chrom == variant.chrom and
                variant.start <= self.end and variant.end >= self.start)


def _source_records(vcf, chromosomes=None):
    try:
        offset = vcf.tell()
        for row, record in enumerate(vcf, 1):
            if chromosomes is not None:
                chromosomes.add(record.chrom)
            yield row, offset, record
            offset = vcf.tell()
    except Exception as error:
        if chromosomes is not None:
            abort_vcf_read(error)
        raise


def parse_chrom(chrom: str) -> int:
    """
    Convert the chromosome string to an integer that reflects a more natural
    ordering (e.g., 1 < 2 < ... < 10 < X < Y, etc.). 
    """
    # Remove common prefix like 'chr' if present
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    
    try:
        return int(chrom)
    except ValueError:
        logger.error(f"Non-standard chromosome name detected, chrom: {chrom}. Please encode it as an integer manually.")
        raise click.Abort()


def count_overlapping_variants(groups) -> int:
    """Count members of overlapping groups, excluding SNP/pass-through groups."""
    return sum(len(group.variants) for group in groups)


def process_variants(config, *, validate_reference=False) -> List[VariantGroup]:
    """
    Process a VCF file, sorting all variants by chromosome order 
    (using parse_chrom) and by their start coordinate, and then grouping 
    overlapping variants into VariantGroup objects.
    """
    try:
        vcf = pysam.VariantFile(config.vcf_file)
    except Exception as e:
        if validate_reference:
            abort_vcf_read(e)
        raise InputError(f"Failed to open VCF file: {str(e)}")
        
    # Keep one full HTSlib parse, including validation of sample columns.
    # Contigs in the header alone do not describe which records are present.
    chromosomes = set() if validate_reference else None
    sites = parallel_records(config.vcf_file, vcf, config.threads) if config.threads > 1 else None
    if sites is None:
        records = _source_records(vcf, chromosomes)
    else:
        if chromosomes is not None:
            chromosomes.update(site.chrom for _, site in sites)
        records = ((i, offset, site) for i, (offset, site) in enumerate(sites, 1))
    all_variants = []
    single_group = [] 
    inv_group = [] 
    var_not_align_count = 0 
    var_not_align_list = []
    var_not_standard_count = 0
    snp_group = []
    var_not_aligned_group = []

    base = {"A","T","C","G","N"}
    def is_simple_base(seq: str) -> bool:
        return set(seq.upper()) <= base

    reference = None
    with tqdm(desc="Reading variants",unit='variants') as pbar:
        try:
            if config.ref_fasta:
                reference = pysam.FastaFile(config.ref_fasta)
            var_bp_all = 0
            var_bp_max = 0
            for source_row, offset, record in records:
                chrom, pos = record.chrom, record.pos
                if any(a.upper() == '<INS>' for a in record.alts):
                    raise InputError(f"{chrom}:{pos}: symbolic <INS> requires a sequence-resolved ALT. "
                                     "Flanking sequences cannot establish the full insertion.")
                if reference is not None:
                    end = pos + len(record.ref) - 1
                    if pos < 1 or end > reference.get_reference_length(chrom):
                        raise InputError(f"{chrom}:{pos}: REF outside FASTA bounds (row {source_row}).")
                    if reference.fetch(chrom, pos - 1, end).upper() != record.ref.upper():
                        raise InputError(f"{chrom}:{pos}: REF does not match FASTA (row {source_row}).")
                if list(record.alts) == ['<INV>']:
                    inv = Variant(
                        source_row=source_row, _offset=offset,
                        chrom=record.chrom,
                        start=record.pos,
                        end=record.pos + len(record.ref) - 1,
                        ref=record.ref,
                        alt=list(record.alts)
                    )
                    inv_group.append(inv) 

                elif list(record.alts) == ['<DEL>']:
                    if reference is None:
                        raise InputError(f"{chrom}:{pos}: symbolic <DEL> requires --ref.")
                    if not pos < record.stop <= reference.get_reference_length(chrom):
                        raise InputError(f"{chrom}:{pos}: invalid <DEL> end or outside FASTA bounds.")
                    ref_seq = reference.fetch(chrom, pos - 1, record.stop).upper()
                    alt_base = ref_seq[0]

                    variant = Variant(
                        source_row=source_row, _offset=offset,
                        chrom=record.chrom,
                        start=record.pos,
                        end=record.stop,
                        ref=ref_seq,
                        alt=[alt_base]
                    )

                    var_bp = abs(len(variant.ref) - len(variant.alt[0]))
                    var_bp_max = max(var_bp_max, var_bp)
                    var_bp_all += var_bp
                    all_variants.append(variant)

                else:
                    if_snp = False
                    if_not_aligned = False
                    # Modify pos，ref and alt, left-aligned
                    chrom = record.chrom
                    start = record.pos
                    pos = start
                    ref = record.ref
                    alt = list(record.alts)
                    ref_len = len(ref)
                    alt_len = len(alt[0])
                    end = pos + ref_len -1
                    if not is_simple_base(ref) or not is_simple_base(alt[0]):
                        if var_not_standard_count == 0:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')
                            logger.warning(
                                f"Detected illegal REF/ALT base at chrom:{chrom}, pos:{pos}. "
                                f"Possible wrong VCF. Please check."
                            )
                        else:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')
                        var_not_standard_count += 1
                        var_not_aligned = Variant(
                            source_row=source_row, _offset=offset,
                            chrom=chrom,
                            start=pos,
                            end=end,
                            ref=ref,
                            alt=alt
                        )
                        var_not_aligned_group.append(var_not_aligned)
                        if_not_aligned = True

                    elif ref_len == 1 and alt_len == 1: # SNP
                        snp = Variant(
                            source_row=source_row, _offset=offset,
                            chrom=chrom,
                            start=pos,
                            end=end,
                            ref=ref,
                            alt=alt
                        )
                        snp_group.append(snp) # to new group 
                        if_snp = True                     

                    elif ref_len != 1 and alt_len != 1: # not left-aligned or complex variant
                        if var_not_align_count == 0:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')
                            logger.warning(f"Warning: Unaligned variant detected, chrom: {chrom}, pos: {pos}. \
                                           \nPlease check; the software will save these variants into nLAV.vcf")
                        else:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')

                        var_not_align_count += 1
                        var_not_aligned = Variant(
                            source_row=source_row, _offset=offset,
                            chrom=chrom,
                            start=pos,
                            end=end,
                            ref=ref,
                            alt=alt
                        )
                        var_not_aligned_group.append(var_not_aligned)
                        if_not_aligned = True

                    elif ref[0].upper() != alt[0][0].upper():
                        if var_not_standard_count == 0:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')
                            logger.warning(f"Detected variant where either REF or ALT is 1 bp long, but the first base differs, indicating possible complex substitution events\
                                            \nchrom: {chrom}, pos: {pos}. Please check the VCF file.")
                        else:
                            var_not_align_list.append(f'chrom:{chrom}, pos:{pos}')
                        var_not_standard_count += 1
                        var_not_aligned = Variant(
                            source_row=source_row, _offset=offset,
                            chrom=chrom,
                            start=pos,
                            end=end,
                            ref=ref,
                            alt=alt
                        )
                        var_not_aligned_group.append(var_not_aligned)
                        if_not_aligned = True
                    
                    
                    if (if_snp == False) and (if_not_aligned == False):
                        variant = Variant(
                            source_row=source_row, _offset=offset,
                            chrom=chrom,
                            start=pos,
                            end=end,
                            ref=ref,
                            alt=alt
                        )
                        var_bp = abs(len(variant.ref)-len(variant.alt[0]))
                        var_bp_max = max(var_bp_max, var_bp)
                        var_bp_all += var_bp
                        all_variants.append(variant)
                pbar.update(1)
            pbar.close()
            log_tqdm_summary(pbar, logger)
        except click.Abort:
            raise
        except Exception as e:
            if validate_reference:
                # A symbolic allele can fail before all contigs have been seen.
                # Preserve preflight error priority without reopening the VCF.
                for _ in records:
                    pass
                check_chromosomes(chromosomes, config.ref_fasta)
            raise InputError(f"Error reading VCF file: {str(e)}")
        finally:
            if reference is not None:
                reference.close()
            vcf.close()

    if validate_reference:
        check_chromosomes(chromosomes, config.ref_fasta)
    del sites
    all_variants.sort(key=lambda v: (parse_chrom(v.chrom), v.start))

    # Filter abnormal variants
    variant_groups = []
    inv_groups = []
    snp_groups = []
    var_not_aligned_groups = []
    current_group = None
    inv_count = len(inv_group)
    snp_count = len(snp_group)
    var_abnormal_count = var_not_align_count +  var_not_standard_count
    variant_count = len(all_variants) + len(var_not_aligned_group) + inv_count + snp_count

    if var_abnormal_count != 0:
        log_path = os.path.join(config.output_dir, "VCF_normalization_failed.log", )
        logger.warning(
    f"Warning: A total of {var_not_align_count + var_not_standard_count} variants may not be properly left-aligned.\n"
    "Please refer to the README for normalization instructions and double-check your VCF input.\n"
    f"(Detailed log saved at: {log_path})"
)
        with open(log_path, "w") as f:
            f.write(f"{var_not_align_count} variants have redundant REF and ALT sequence overlap (i.e., both REF and ALT are longer than 1 bp)\n")
            f.write(f"{var_not_standard_count} variants have non-matching bases at the first position of REF and ALT\n")
            f.write("These issues may indicate that your VCF is not left-aligned or not normalized properly.\n")
            f.write(f"Abnormal variants account for {100*(var_not_align_count + var_not_standard_count)/variant_count:.2f}% of all detected variants.\n")
            f.write("Please check the following variant records:\n")
            for item in var_not_align_list:
                f.write(item + "\n")

    # Process inv_group
    if inv_group:
        for inv in inv_group:
            inv_current_group = VariantGroup(inv.chrom)
            inv_current_group.add_variant(inv)
            inv_groups.append(inv_current_group)

        logger.info(f"Detecting {inv_count} inversion(s)")

    # Process snp_group
    if snp_group:
        for snp in snp_group:
            snp_current_group = VariantGroup(snp.chrom)
            snp_current_group.add_variant(snp)
            snp_groups.append(snp_current_group)

        logger.info(f"Detecting {snp_count} SNP(s)")

    # Process var_not_aligned_group
    if var_not_aligned_group:
        for var in var_not_aligned_group:
            var_current_group = VariantGroup(var.chrom)
            var_current_group.add_variant(var)
            var_not_aligned_groups.append(var_current_group)

        logger.warning(f"Detecting {var_abnormal_count} variant(s) of not normalized")

    # Grouping variants
    for variant in all_variants:
        if current_group is None:
            # First variant
            current_group = VariantGroup(variant.chrom)
            current_group.add_variant(variant)
        else:
            # If chromosome is different or they do not overlap, start a new group
            if (current_group.chrom != variant.chrom or 
                not current_group.overlaps(variant)):
                variant_groups.append(current_group)
                current_group = VariantGroup(variant.chrom)
                current_group.add_variant(variant)
            else:
                # Still in the same group
                current_group.add_variant(variant)


    # Add the last group if it exists
    if current_group is not None:
        variant_groups.append(current_group)


    multi_group = []
    multi_var_bp = 0
    multi_var_bp_max = 0
    single_lav_count = 0
    multi_var_bp_all = 0
    variant_max = None

    # inv_groups to single
    for i in range(len(inv_groups)):
        single_group.append(inv_groups[i])
    single_lav_count += len(inv_groups)

    for i in range(len(var_not_aligned_groups)):
        single_group.append(var_not_aligned_groups[i])
    single_lav_count += len(var_not_aligned_groups)
    
    for i in range(len(variant_groups)):
        if len(variant_groups[i].variants) == 1:
            single_group.append(variant_groups[i])
            single_lav_count += 1
        else:
            multi_group.append(variant_groups[i])
            for n in range(len(variant_groups[i].variants)):
                variant = variant_groups[i].variants[n]
                ref_bp = len(variant.ref)
                alt_bp = len(variant.alt[0])
                multi_var_bp = abs(ref_bp - alt_bp)
                multi_var_bp_all += multi_var_bp
                if multi_var_bp_max < multi_var_bp:
                    multi_var_bp_max = multi_var_bp
                    variant_max = variant

    overlapping_count = count_overlapping_variants(multi_group)
    non_snp_count = variant_count - snp_count
    percentage_lav_overlapped = (
        100.0 * overlapping_count / non_snp_count if non_snp_count else 0.0
    )
    single_group.sort(key=lambda g: (parse_chrom(g.chrom), g.start, g.variants[0].source_row))
    logger.info(f"Total base pairs to be processed: {var_bp_all:,}, max per variant: {var_bp_max:,}")
    logger.info(f"After grouping: {multi_var_bp_all:,} base pairs, max per variant: {multi_var_bp_max:,}")
    if variant_max:
        logger.info(f"Max variant located at: chromosome {variant_max.chrom}, position {variant_max.start:,}")
    logger.info(f"{single_lav_count:,} LAV(s) retained in nLAV.vcf")
    logger.info(f"Percentage of overlapping LAVs: {percentage_lav_overlapped:.2f}%")

    return multi_group, single_lav_count, multi_var_bp_all, percentage_lav_overlapped, single_group, inv_count, variant_count, snp_groups


def _write_group_vcf(config, groups, name):
    """Replay original VCF lines in group order, including duplicate records."""
    path = os.path.join(config.output_dir, name + ".vcf")
    if os.path.exists(path) and os.path.samefile(path, config.vcf_file):
        raise InputError("Input and output VCF must differ.")
    with pysam.VariantFile(config.vcf_file) as vcf:
        if vcf.format != "VCF":
            raise InputError("Expected a VCF file.")
        reader = pysam.BGZFile if vcf.compression == "BGZF" else open
    with reader(str(config.vcf_file), "rb") as src, open(path, "wb") as out:
        # BGZFile strips line breaks, while plain file iteration keeps them.
        for line in src:
            out.write(line if line.endswith(b"\n") else line + b"\n")
            if line.startswith(b"#CHROM\t"):
                break
        else:
            raise InputError("Missing #CHROM header in input VCF.")

        # Walk consecutive rows without seeking. A contig may be visited out of
        # input order because the grouping pass sorts chromosomes numerically.
        if not groups:
            return path
        previous = 0
        unit = "groups" if name == "oLAV" else "variants"
        for group in tqdm(groups, desc=f"Generating {name}", unit=unit):
            for variant in group.variants:
                if variant.source_row != previous + 1:
                    src.seek(variant._offset)
                line = src.readline()
                prefix = f"{variant.chrom}\t{variant.start}\t".encode()
                if not variant.source_row or not line.startswith(prefix):
                    raise InputError(f"Cannot replay source row {variant.source_row} for {name}.")
                out.write(line if line.endswith(b"\n") else line + b"\n")
                previous = variant.source_row
    return path


def filter_vcf(config, single_group, snp_groups):
    output_vcf = _write_group_vcf(config, single_group, "nLAV")
    logger.info(f"Non-overlapping LAVs(nLAVs) saved at {output_vcf}")
    if snp_groups:
        output_vcf = _write_group_vcf(config, snp_groups, "SNP")
        logger.info(f"SNP VCF file saved at {output_vcf}")
    return "nLAV.vcf"


def make_oLAV(config, multi_group):
    output_vcf = _write_group_vcf(config, multi_group, "oLAV")
    logger.info(f"Overlapping LAVs(oLAVs) saved at {output_vcf}")
