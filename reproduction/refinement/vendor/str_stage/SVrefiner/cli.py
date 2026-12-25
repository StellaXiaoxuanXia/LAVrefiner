import os
import time
import click
import shutil
import logging
import datetime
from pathlib import Path
from .config import Config
from .utils.logging_utils import *
from .genotype.genotype_mapper import *
from .genotype.matrix_generator import *
from .rSV.rSV_generator import rSV_generator
from .alignment.alignment import run_alignments
from .utils.file_utils import check_vcf_vs_fasta
from .variant_processing.fasta_generator import generate_fasta_sequences
from .variant_processing.vcf_parser import process_variants, filter_vcf, make_oSV
####
from .TR_align.manager import TRAlignmentManager
from .TR_align.motif_utils import VcfIndexManager
from .utils.tr_splitter import split_vcf_by_tr
from .QC.qc_engine import run_qc
####
logger = get_logger(__name__)


def common_options(require_ref: bool = True):
    """
    Decorator factory: add common CLI options.
    If require_ref=False, do not add --ref option.
    """
    def decorator(func):
        options = [
            click.option('--vcf', required=True, help='Input VCF file'),
        ]

        if require_ref:
            options.append(
                click.option('--ref', required=True, help='Reference FASTA file')
            )

        options.extend([
            click.option('--out', required=True, help='Output directory'),
            click.option('--threads', default=10, type=int, help='Number of threads'),
            click.option(
                '--write-matrix',
                default='NO',
                type=str,
                callback=lambda ctx, param, value: value.upper() == "YES",
                help='Write X & T matrices (YES/NO)'
            ),
            click.option('--tr-vcf', default=None, help='Path to TRCompDB VCF for TR mode (Optional)'),
        ])

        for opt in options:
            func = opt(func)
        return func

    return decorator


def check_tools(*tools):
    """
    Check if required tools are available in the user's PATH.
    Raise an error if any tool is missing.
    """
    missing_tools = [tool for tool in tools if shutil.which(tool) is None]
    if missing_tools:
        raise RuntimeError(
            f"The following tools are missing from your environment: {', '.join(missing_tools)}. "
            f"Please ensure they are installed and accessible from your PATH."
        )


@click.group()
@click.version_option("0.3.0", prog_name="SVrefiner", message="""
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
SVrefiner - A Python tool for generating refined Structured Variants (rSVs)  
Version %(version)s - Contact: fenglostmet@tju.edu.cn
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
""")
def cli():
    """A Python tool for generating refined Structured Variants (rSVs)."""
    pass


@cli.command("stats")
@common_options(require_ref=False)
def stats(vcf: str, out: str, threads: int, write_matrix: bool, tr_vcf):
    """Only get overlapping information of input VCF."""
    setup_logging(Path(out) / "stats.log")
    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        log_thread_info(threads)

        log_step("Processing VCF")

        config = Config(
            vcf_file=vcf,
            ref_fasta=None,
            output_dir=out,
            threads=threads
        )

        grouped_variants_list, single_sv_count, \
        multi_bp, percentage_sv_overlapped, \
        single_group, inv_count, variant_count, snp_groups = process_variants(config)

        stats_dict = {
            "Total variants": f"{variant_count:,}",
            "INV count": f"{inv_count:,}",
            "SNP count": f"{len(snp_groups):,}",
            "nSV (non-overlap) count": f"{single_sv_count:,}",
            "Overlapping SVs": f"{variant_count - single_sv_count:,}",
            "Overlapping SVs percentage": f"{percentage_sv_overlapped:.2f}%",
            "Total variant groups": f"{len(grouped_variants_list):,}",
        }

        end_time = time.time()
        runtime = end_time - start_time
        log_step("Summary")
        log_summary_block(
            cmd=get_clean_command(),
            start=start_time,
            duration=runtime,
            stats=stats_dict,
        )
        log_all_warnings_and_errors()

    except Exception as e:
        logger.error(f"Error in stats: {str(e)}")
        logging.error(f"Error in stats: {str(e)}")
        raise click.Abort()


@cli.command("align")
@common_options(require_ref=True)
def align_time(vcf: str, ref: str, out: str, threads: int, write_matrix: bool):
    """Do alignment of overlapping SVs"""
    setup_logging(Path(out) / "align.log")
    start_time = time.time()
    log_step("Step 1 Processing VCF and generating FASTA")
    config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads)
    grouped_variants_list, _, _, _, \
    _, _, _, _ = process_variants(config)

    grouped_variants_dict = {}
    for group in grouped_variants_list:
        grouped_variants_dict.setdefault(group.chrom, []).append(group)
    total_groups = sum(len(groups) for groups in grouped_variants_dict.values())
    logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

    fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(config, grouped_variants_dict, total_groups)
    logger.info(f"FASTA file created: {fasta_path}")

    log_step("Step 2 Running alignments")
    alignments_config = Config(grouped_variants_file=fasta_path, ref_fasta=ref, output_dir=out, threads=threads)
    run_alignments(alignments_config, fasta_path, has_insertion_dict, poly_ins_list)
    logger.info("Alignments completed. Results saved in 'alignment_results' directory.")    
    end_time = time.time()
    total_time = end_time - start_time
    hours, remainder = divmod(total_time, 3600)
    minutes, seconds = divmod(remainder, 60)
    log_step(f"Total runtime: {int(hours)}:{int(minutes):02d}:{int(seconds):02d}")


@cli.command("process-vcf")
@common_options(require_ref=False)
def process_vcf(vcf: str, out: str, threads: int, write_matrix: bool):
    """Process overlapping variants, group them, and generate nSVs, oSVs. 
    This step produces 'variants_pre_aligned.fasta', 'oSV,vcf' and 'nSV.vcf'."""
    setup_logging(Path(out) / "process_vcf.log")
    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        log_thread_info(threads)

        log_step("Processing VCF")
        config = Config(vcf_file=vcf, ref_fasta=None, output_dir=out, threads=threads)
        grouped_variants_list, single_sv_count, \
        multi_bp, percentage_sv_overlapped, \
        single_group, inv_count, variant_count, snp_groups = process_variants(config)

        est_time = multi_bp / 3000
        hours, remainder = divmod(est_time, 3600)  
        minutes, _ = divmod(remainder, 60)  
        click.echo(f"Estimated runtime: {int(hours)}:{int(minutes):02d}:00")
        click.echo(click.style("Note: Actual runtime depends on CPU performance.", fg="yellow"))

        click.echo("Processing non-overlapping SVs (nSVs) and generating nSV.vcf...")
        _ = filter_vcf(config, single_group, snp_groups)

        click.echo("Processing overlapping SVs (oSVs) and generating oSV.vcf...")
        make_oSV(config, grouped_variants_list) # make oSV.vcf
        
        stats = {
                    "Total variants": f"{variant_count:,}",
                    "INV count": f"{inv_count:,}",
                    "nSV count": f"{single_sv_count:,}",
                    "Excluded SNP count": f"{len(snp_groups)}",
                    "Overlapping SVs": f"{variant_count - single_sv_count:,}",
                    "Overlapping SVs percentage": f"{percentage_sv_overlapped:.2f}%",
                    "Total variant groups": f"{len(grouped_variants_list):,}",
                }
  
        end_time = time.time()
        runtime = end_time - start_time
        log_step("Summary")
        log_summary_block(
            cmd=get_clean_command(),
            start=start_time,
            duration=runtime,
            stats=stats)
        log_all_warnings_and_errors()

    except Exception as e:
        logger.info(f"Error in process-vcf: {str(e)}", err=True)
        logging.error(f"Error in process-vcf: {str(e)}")
        raise click.Abort()


@cli.command("run-all")
@common_options(require_ref=True)
def run_all(vcf: str, ref: str, out: str, threads: int, write_matrix: bool, tr_vcf: str = None):
    """Execute the complete variant processing pipeline."""
    setup_logging(Path(out) / "run-all.log")
    check_tools("mafft")
    check_vcf_vs_fasta(vcf, ref)
    writedown = write_matrix

    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        log_thread_info(threads)

        # Step 1: 读取 VCF
        log_step("Step 1 Processing VCF")
        config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads, tr_vcf=tr_vcf)
        
        grouped_variants_list, single_sv_count, \
        multi_bp, percentage_sv_overlapped, \
        single_group, inv_count, variant_count, snp_groups = process_variants(config)

        total_groups = len(grouped_variants_list)

        est_time = multi_bp / 3000
        hours, remainder = divmod(est_time, 3600)  
        minutes, _ = divmod(remainder, 60)  
        click.echo(f"Estimated runtime: {int(hours)}:{int(minutes):02d}:00")
        click.echo(click.style("Note: Actual runtime depends on CPU performance.", fg="yellow"))

        click.echo("Processing non-overlapping SVs (nSVs) and generating nSV.vcf...")
        nSV_name = filter_vcf(config, single_group, snp_groups)

        click.echo("Processing overlapping SVs (oSVs) and generating oSV.vcf...")
        make_oSV(config, grouped_variants_list) 
        
        grouped_variants_dict = {}
        for group in grouped_variants_list:
            grouped_variants_dict.setdefault(group.chrom, []).append(group)
        
        logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

        has_insertion_dict = {}
        poly_ins_list = []

        # Step 1b: Generate FASTA (with Reference and Pre-alignment)
        log_step("Step 1b Generating FASTA")
        fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(config, grouped_variants_dict, total_groups)
        logger.info(f"FASTA file created: {fasta_path}")

        # Step 2: Run Alignments (Hybrid: MAFFT + TR-Aware)
        log_step("Step 2 Running Alignments (Hybrid Mode)")
        if tr_vcf:
            logger.info(f"TR Mode Enabled within Alignment Engine. Using DB: {tr_vcf}")
        
        alignments_config = Config(grouped_variants_file=fasta_path, ref_fasta=ref, output_dir=out, threads=threads)
        alignment_results = run_alignments(alignments_config, fasta_path, has_insertion_dict, poly_ins_list, tr_vcf=tr_vcf)
        
        # Collect TR_DIV, TR_TYPE and RL for each group.
        tr_metadata = {}
        if alignment_results:
            for res in alignment_results:
                if res:
                    entry = {}
                    if res.tr_div is not None:
                        entry["TR_DIV"] = res.tr_div
                    if res.tr_type is not None:
                        entry["TR_TYPE"] = res.tr_type
                    if res.rl is not None:
                        entry["RL"] = res.rl
                    
                    if entry:
                        tr_metadata[res.group_id] = entry
        
        logger.info("Alignments completed.")

        # Step 3: rSV Generation (Matrix Construction)
        log_step("Step 3 Generating rSVs")
        matrix_dir = Path(out) / "matrix_results"
        
        # Pass repeat annotations to the variant generator.
        rSV_generator(out, has_insertion_dict, threads, tr_metadata=tr_metadata)
        logger.info("rSV matrix generation completed.")

        # Step 4: Genotype Mapping and VCF Generation
        log_step("Step 4 Genotype Mapping and VCF Generation")
        
        rSV_meta_csv = os.path.join(out, "rSV_meta.csv")
        rSV_vcf = os.path.join(out, "rSV.vcf")

        if writedown:
            sample_names, _ = process_vcf_to_x_matrix(out, matrix_dir, writedown=True)
            compute_t_matrix(matrix_dir)
            click.echo("D, X, and T matrices successfully generated.")
            rSV_count, sample_names2, gt_buffer = load_encoded_gt_from_matrix_dir(out)
            logging.info(f"rSV count: {rSV_count:,}")
            vcf_generate_from_gt(rSV_meta_csv, rSV_vcf, sample_names2, gt_buffer)
        else:
            click.echo("Generating rSV.vcf in streamed mode...")
            rSV_count, sample_names = build_rsv_vcf_streamed_nobuf(
                vcf_dir=out,
                output_dir=matrix_dir,
                meta_csv_file=rSV_meta_csv,
                output_vcf_file=rSV_vcf,
                strict_meta_group_check=True,
                SAMPLE_CHUNK=4096 
            )
            logging.info(f"rSV count: {rSV_count:,}")

        logging.info(f"{rSV_vcf} successfully generated!")
        click.echo("Pipeline execution completed!")

        stats = {
            "Total variants": f"{variant_count:,}",
            "Overlapping SVs": f"{variant_count - single_sv_count:,}",
            "Total groups": f"{total_groups:,}",
            "Final rSV count": f"{rSV_count:,}",
            "Mode": "TR-Aware" if tr_vcf else "Standard"
        }
  
        end_time = time.time()
        runtime = end_time - start_time
        log_step("Summary")
        log_summary_block(
            cmd=get_clean_command(),
            start=start_time,
            duration=runtime,
            stats=stats)
        log_all_warnings_and_errors()

    except Exception as e:
        logger.error(f"Critical error in run-all: {str(e)}", exc_info=True)
        raise click.Abort()


@cli.command("make-rsv")
@common_options(require_ref=True)
def make_rSV(vcf: str, ref: str, out: str, threads: int, write_matrix: bool):
    '''If you already have alignment results and oSV.vcf, you can make rSVs by this tag. 
    Ensure the output path remains unchanged.'''
    writedown = write_matrix
    setup_logging(Path(out) / "make-rsv.log")
    start_time = time.time()
    log_step("Step 1 Extracting SV information")
    config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads)

    grouped_variants_list, single_sv_count, \
    _, percentage_sv_overlapped, \
    _, inv_count, variant_count, snp_groups = process_variants(config)

    log_step("Step 2 Converting to VCF format and generating matrices")

    grouped_variants_dict = {}
    for group in grouped_variants_list:
        grouped_variants_dict.setdefault(group.chrom, []).append(group)
    total_groups = sum(len(groups) for groups in grouped_variants_dict.values())
    logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

    fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(config, grouped_variants_dict, total_groups)

    # Create a directory for storing matrices
    matrix_dir = Path(out) / "matrix_results"
    
    sample_names = sample_name_contract(vcf)
    
    click.echo("1. Generating rSV_meta.csv with metadata (positions, reference, and alternate alleles)...")
    rSV_generator(out, has_insertion_dict, threads)

    rSV_meta_csv = os.path.join(out, "rSV_meta.csv")
    rSV_vcf = os.path.join(out, "rSV.vcf")

    if writedown:
        sample_names, _ = process_vcf_to_x_matrix(out, matrix_dir, writedown=True)
        compute_t_matrix(matrix_dir)
        click.echo("D, X, and T matrices successfully generated in 'matrix_results' directory.")
        rSV_count, sample_names2, gt_buffer = load_encoded_gt_from_matrix_dir(out)
        logging.info(f"rSV count: {rSV_count:,}")
        vcf_generate_from_gt(rSV_meta_csv, rSV_vcf, sample_names2, gt_buffer)
    else:
        click.echo("Generating rSV.vcf in streamed mode (no X/T)...")
        rSV_count, sample_names = build_rsv_vcf_streamed_nobuf(
            vcf_dir=out,
            output_dir=matrix_dir,
            meta_csv_file=rSV_meta_csv,
            output_vcf_file=rSV_vcf,
            strict_meta_group_check=True,
            SAMPLE_CHUNK=4096
        )
        logging.info(f"rSV count: {rSV_count:,}")

    logger.info(f"{rSV_vcf} successfully generated!")
    click.echo("Pipeline execution completed!")
    click.echo("All steps completed successfully!")

    stats = {
        "Total variants": f"{variant_count:,}",
        "INV count": f"{inv_count:,}",
        "nSV count": f"{single_sv_count:,}",
        "Excluded SNP count": f"{len(snp_groups)}",
        "Overlapping SVs": f"{variant_count - single_sv_count:,}",
        "Overlapping SVs percentage": f"{percentage_sv_overlapped:.2f}%",
        "Total variant groups": f"{total_groups:,}",
        "Final rSV count": f"{rSV_count:,}"
    }

    end_time = time.time()
    runtime = end_time - start_time
    log_step("Summary")
    log_summary_block(
        cmd=get_clean_command(),
        start=start_time,
        duration=runtime,
        stats=stats)
    log_all_warnings_and_errors()


@cli.command("split-tr")
@click.option('--vcf', required=True, help='Input VCF file')
@click.option('--tr-vcf', required=True, help='Path to TRCompDB VCF')
@click.option('--out', required=True, help='Output directory')
@click.option('--prefix', required=True, help='Output prefix')
def split_tr(vcf: str, tr_vcf: str, out: str, prefix: str):
    """Split VCF into TR and Non-TR variants."""
    setup_logging(Path(out) / "split-tr.log")
    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        
        log_step("Splitting VCF based on TR regions")
        split_vcf_by_tr(vcf, tr_vcf, out, prefix)
        
        end_time = time.time()
        runtime = end_time - start_time
        log_step("Summary")
        
        logger.info(f"Total runtime: {datetime.timedelta(seconds=int(runtime))}")
        
    except Exception as e:
        logger.error(f"Error in split-tr: {str(e)}", exc_info=True)
        raise click.Abort()


@cli.command("QC")
@click.option('--vcf', required=True, help='Input rSV VCF file (supports .vcf.gz)')
@click.option('--out', required=True, help='Output directory')
@click.option('--prefix', required=True, help='Output prefix for the filtered VCF')
@click.option('--tr-div', type=float, default=None, help='Exclude variants with TR_DIV >= threshold (e.g. 0.1)')
@click.option('--exclude', type=click.Choice(['STR', 'VNTR', 'TR']), default=None, help='Exclude variants of a specific TR type. TR = STR + VNTR.')
@click.option('--extract', type=click.Choice(['STR', 'VNTR', 'TR']), default=None, help='Extract ONLY variants of a specific TR type. TR = STR + VNTR.')
@click.option('--min-rl', type=int, default=None, help='Minimum Repeat Length (RL) to keep')
@click.option('--max-rl', type=int, default=None, help='Maximum Repeat Length (RL) to keep')
def qc_command(vcf, out, prefix, tr_div, exclude, extract, min_rl, max_rl):
    """
    Quality Control and Filtering for rSV VCF.
    
    Filter variants based on Motif Divergence (TR_DIV), TR Type (STR/VNTR),
    and Repeat Unit Length (RL).
    """
    setup_logging(Path(out) / "qc.log")
    
    if exclude and extract and exclude == extract:
        logger.error("Cannot exclude and extract the same TR type simultaneously.")
        raise click.Abort()

    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        
        run_qc(
            vcf_path=vcf,
            out_dir=out,
            prefix=prefix,
            tr_div_threshold=tr_div,
            exclude_type=exclude,
            extract_type=extract,
            min_rl=min_rl,
            max_rl=max_rl
        )
        
    except Exception as e:
        logger.error(f"Error in QC: {str(e)}", exc_info=True)
        raise click.Abort()