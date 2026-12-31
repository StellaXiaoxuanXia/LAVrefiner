import os
import csv
import multiprocessing as mp
import tempfile
from contextlib import contextmanager
from dataclasses import replace
import json
from . import __version__
import time
import click
import logging
import datetime
from pathlib import Path
from .config import Config
from .variant_processing import preflight
from .utils.logging_utils import *
from .genotype.genotype_mapper import *
from .genotype.phase_qc import check_groups
from .genotype.matrix_generator import *
from .rLAV.rLAV_generator import rLAV_generator
from .alignment.alignment import run_alignments
from .exceptions import AlignmentError, InputError
from .utils.file_utils import check_vcf_vs_fasta
from .variant_processing.fasta_generator import generate_fasta_sequences
from .variant_processing.vcf_parser import process_variants, filter_vcf, make_oLAV, count_overlapping_variants
from .TR_align.manager import TRAlignmentManager
from .TR_align.motif_utils import VcfIndexManager
from .utils.tr_splitter import split_vcf_by_tr
from .QC.qc_engine import run_qc
from .QC.dosage_calculator import run_dosage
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


phase_option = click.option("--phase-qc", is_flag=True, help="Report phase risks in source groups.")
chrom_option = click.option("--chrom-style", type=click.Choice(["strip-chr", "keep"]),
                            default="strip-chr", help="Remove one chr prefix or keep VCF names.")
exclude_option = click.option("--exclude", multiple=True, metavar="GROUP",
                              help="Skip a whole mixed Group before alignment. Repeat for more groups.")


mafft_option = click.option(
    "--mafft", metavar="PATH",
    help="Override bundled MAFFT 7.526 with an executable path or command name.",
)


@click.group()
@click.version_option(__version__, prog_name="LAVrefiner", message="""
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
LAVrefiner - A Python tool for generating refined Length-Altering Variants (rLAVs)  
Version %(version)s - Contact: fenglostmet@tju.edu.cn
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
""")
def cli():
    """A Python tool for generating refined Length-Altering Variants (rLAVs)."""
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

        grouped_variants_list, single_lav_count, \
        multi_bp, percentage_lav_overlapped, \
        single_group, inv_count, variant_count, snp_groups = process_variants(config)

        preflight.preview(grouped_variants_list, Path(out) / "stats.log")
        stats_dict = {
            "Total variants": f"{variant_count:,}",
            "INV count": f"{inv_count:,}",
            "SNP count": f"{len(snp_groups):,}",
            "nLAV (non-overlap) count": f"{single_lav_count:,}",
            "Overlapping LAVs": f"{count_overlapping_variants(grouped_variants_list):,}",
            "Overlapping LAVs percentage": f"{percentage_lav_overlapped:.2f}%",
            "Total variant groups": f"{len(grouped_variants_list):,}",
        }

        # --- [Enhanced] TR Analysis ---
        if tr_vcf:
            logger.info(f"Analyzing TR variants using database: {tr_vcf}")
            if os.path.exists(tr_vcf):
                tr_index = VcfIndexManager(tr_vcf)
                
                # Helper function to count TRs in a list of groups
                def get_tr_counts(groups):
                    str_c, vntr_c, total_c = 0, 0, 0
                    for grp in groups:
                        for var in grp.variants:
                            total_c += 1
                            match = tr_index.search_region(var.chrom, var.start, var.end)
                            if match:
                                _, _, _, motifs = match
                                if motifs:
                                    if len(motifs[0]) > 6:
                                        vntr_c += 1
                                    else:
                                        str_c += 1
                    return str_c, vntr_c, total_c

                # 1. Calculate for Overlapping LAVs
                ov_str, ov_vntr, ov_total = get_tr_counts(grouped_variants_list)
                ov_tr = ov_str + ov_vntr

                # 2. Calculate for Non-overlapping LAVs (nLAVs)
                nov_str, nov_vntr, nov_total = get_tr_counts(single_group)
                nov_tr = nov_str + nov_vntr

                # 3. Calculate for SNPs (to complete the Total count)
                snp_str, snp_vntr, snp_total = get_tr_counts(snp_groups)
                snp_tr = snp_str + snp_vntr

                # 4. Grand Totals
                total_str = ov_str + nov_str + snp_str
                total_vntr = ov_vntr + nov_vntr + snp_vntr
                total_tr = total_str + total_vntr
                grand_total_vars = ov_total + nov_total + snp_total

                # Helper for formatted string with percentage
                def fmt(cnt, base, label):
                    pct = (cnt / base * 100) if base > 0 else 0.0
                    return f"{cnt:,} ({pct:.2f}% of {label})"

                stats_dict["----------------"] = "----------------"
                stats_dict["TR Analysis DB"] = os.path.basename(tr_vcf)
                
                # --- Total Statistics ---
                stats_dict["Total TR (STR+VNTR)"] = fmt(total_tr, grand_total_vars, "Total Variants")
                stats_dict["  - Total STR"] = fmt(total_str, grand_total_vars, "Total Variants")
                stats_dict["  - Total VNTR"] = fmt(total_vntr, grand_total_vars, "Total Variants")

                # --- Overlapping Statistics ---
                stats_dict["---- Overlapping ----"] = "----------------"
                stats_dict["Overlapping TR"] = fmt(ov_tr, ov_total, "Overlapping LAVs")
                stats_dict["  - Overlap STR"] = fmt(ov_str, ov_total, "Overlapping LAVs")
                stats_dict["  - Overlap VNTR"] = fmt(ov_vntr, ov_total, "Overlapping LAVs")

                # --- Non-Overlapping Statistics ---
                stats_dict["---- Non-Overlapping ----"] = "----------------"
                stats_dict["nLAV TR"] = fmt(nov_tr, nov_total, "nLAVs")
                stats_dict["  - nLAV STR"] = fmt(nov_str, nov_total, "nLAVs")
                stats_dict["  - nLAV VNTR"] = fmt(nov_vntr, nov_total, "nLAVs")
                
            else:
                logger.warning(f"TR VCF file not found: {tr_vcf}")
        # ---------------------------------

        end_time = time.time()
        runtime = end_time - start_time
        log_step("Summary")
        log_summary_block(
            cmd=get_clean_command(),
            start=start_time,
            duration=runtime,
            stats=stats_dict,
        )

    except Exception as e:
        logger.error(f"Error in stats: {str(e)}")
        logging.error(f"Error in stats: {str(e)}")
        raise click.Abort()


def _cache_tr_metadata(out, results):
    metadata = {}
    for res in results or []:
        if res:
            fields = {"TR_DIV": res.tr_div, "TR_TYPE": res.tr_type, "RL": res.rl}
            entry = {k: v for k, v in fields.items() if v is not None}
            if entry:
                metadata[res.group_id] = entry
    with (Path(out) / "tr_metadata.json").open("w") as handle:
        json.dump(metadata, handle)
    return metadata


def _project_groups(out, groups, write_matrix, *, staging=None):
    if not write_matrix and staging is None:
        click.echo("Generating rLAV.vcf in streamed mode...")
    path = Path(out) / "rLAV.vcf"
    count, _ = build_rlav_vcf_streamed_nobuf(
        out, Path(out) / "matrix_results", Path(out) / "rLAV_meta.csv", path,
        groups=groups, write_matrix=write_matrix, staging=staging)
    if not groups:
        logger.info("No overlapping groups found. No matrices were written.")
    elif all(g.excluded for g in groups):
        logger.info("All groups excluded. No matrices were written.")
    elif write_matrix and staging is None:
        click.echo("D, X, and T matrices successfully generated.")
    logger.info(f"rLAV count: {count:,}")
    logger.info(f"{path} successfully generated!")
    return count


@cli.command("align")
@common_options(require_ref=True)
@mafft_option
@exclude_option
def align_time(vcf: str, ref: str, out: str, threads: int, write_matrix: bool, tr_vcf: str = None, mafft: str = None, exclude=()):
    """Do alignment of overlapping LAVs"""
    setup_logging(Path(out) / "align.log")
    start_time = time.time()
    
    logger.info(f"{'Command:':<5}{get_clean_command()}")
    logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    log_thread_info(threads)
    
    log_step("Step 1 Processing VCF and generating FASTA")
    config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads, tr_vcf=tr_vcf)
    
    grouped_variants_list, _, _, _, \
    _, _, _, _ = process_variants(config)

    preflight.preview(grouped_variants_list, Path(out) / "align.log")
    active = preflight.plan(grouped_variants_list, exclude)
    grouped_variants_dict = {}
    for group in active:
        grouped_variants_dict.setdefault(group.chrom, []).append(group)
    total_groups = sum(len(groups) for groups in grouped_variants_dict.values())
    logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

    fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(config, grouped_variants_dict, total_groups)
    logger.info(f"FASTA file created: {fasta_path}")

    log_step("Step 2 Running alignments")
    if tr_vcf:
        logger.info(f"TR Mode Enabled within Alignment Engine. Using DB: {tr_vcf}")
        
    alignments_config = Config(grouped_variants_file=fasta_path, ref_fasta=ref, output_dir=out, threads=threads, mafft=mafft)
    
    try:
        alignments_config.contigs = config.contigs
        alignment_results = run_alignments(alignments_config, fasta_path, has_insertion_dict, poly_ins_list, tr_vcf=tr_vcf)
    except AlignmentError as exc:
        logger.error("Alignment failed: %s", exc)
        raise click.Abort() from exc
    
    _cache_tr_metadata(out, alignment_results)
    preflight.save_plan(out, grouped_variants_list)
    logger.info("Alignments completed. Results saved in 'alignment_results' directory.")    
    end_time = time.time()
    total_time = end_time - start_time
    hours, remainder = divmod(total_time, 3600)
    minutes, seconds = divmod(remainder, 60)
    log_step(f"Total runtime: {int(hours)}:{int(minutes):02d}:{int(seconds):02d}")


def _read_groups(vcf, ref, out, threads, tr_vcf, chrom_style="strip-chr"):
    """Check contigs during grouping, including records that pass through."""
    try:
        config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads, tr_vcf=tr_vcf)
    except FileNotFoundError:
        # Config checks paths before any records are read.
        if ref:
            check_vcf_vs_fasta(vcf, ref)
        raise
    config.chrom_style = chrom_style
    return config, process_variants(config, validate_reference=bool(ref))


@cli.command("process-vcf")
@common_options(require_ref=False)
@click.option('--ref', default=None, help='Reference FASTA file (optional, also used to resolve symbolic alleles)')
@chrom_option
@phase_option
def process_vcf(vcf: str, out: str, threads: int, write_matrix: bool, tr_vcf: str = None, ref: str = None, chrom_style="strip-chr", phase_qc=False):
    """Process overlapping variants, group them, and generate nLAVs, oLAVs. 
    This step produces oLAV.vcf and nLAV.vcf."""
    setup_logging(Path(out) / "process_vcf.log")
        
    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        log_thread_info(threads)

        log_step("Processing VCF")
        config, result = _read_groups(vcf, ref, out, threads, tr_vcf, chrom_style)
        (grouped_variants_list, single_lav_count, multi_bp, percentage_lav_overlapped,
         single_group, inv_count, variant_count, snp_groups) = result
        config.contigs.write(Path(out) / "contig_map.tsv")
        preflight.preview(grouped_variants_list, Path(out) / "process_vcf.log")

        est_time = multi_bp / 3000
        hours, remainder = divmod(est_time, 3600)  
        minutes, _ = divmod(remainder, 60)  
        click.echo(f"Estimated runtime: {int(hours)}:{int(minutes):02d}:00")
        click.echo(click.style("Note: Actual runtime depends on CPU performance.", fg="yellow"))

        click.echo("Processing non-overlapping LAVs (nLAVs) and generating nLAV.vcf...")
        _ = filter_vcf(config, single_group, snp_groups)

        click.echo("Processing overlapping LAVs (oLAVs) and generating oLAV.vcf...")
        make_oLAV(config, grouped_variants_list)
        if phase_qc:
            check_groups(out, grouped_variants_list)
        
        stats = {
                    "Total variants": f"{variant_count:,}",
                    "INV count": f"{inv_count:,}",
                    "nLAV count": f"{single_lav_count:,}",
                    "Excluded SNP count": f"{len(snp_groups)}",
                    "Overlapping LAVs": f"{count_overlapping_variants(grouped_variants_list):,}",
                    "Overlapping LAVs percentage": f"{percentage_lav_overlapped:.2f}%",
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

    except click.Abort:
        raise
    except Exception as e:
        logging.error(f"Error in process-vcf: {str(e)}")
        raise click.Abort()


def _component_workers(threads, total_groups):
    # A small batch of per-group scans costs more to schedule on many threads.
    # Keep the original queue, group order and numeric code in both cases.
    return 1 if total_groups <= 32 else threads


def _replay_worker(sender, config, single, snps, groups):
    """Signal only after oLAV has closed. Preserve the original error priority."""
    with sender:
        overlap_error = None
        try:
            make_oLAV(config, groups)
        except Exception as exc:
            overlap_error = exc
        sender.send(overlap_error is None)
        try:
            filter_vcf(config, single, snps)
        except Exception as exc:
            sender.send(exc)
        else:
            sender.send(overlap_error)


class _ReplayBudget:
    """Reserve one CPU for replay until the writer exits."""
    def __init__(self, threads, worker=None, reader=None, staging=None):
        self.threads = threads
        self.worker = worker
        self.reader = reader
        self.staging = staging
        self.ready = None

    def __call__(self):
        return self.threads - int(self.worker is not None and self.worker.is_alive())

    def wait_for_overlap(self):
        if self.ready is None:
            try:
                self.ready = self.reader.recv()
            except EOFError:
                self.ready = False
        return self.ready

    def finish(self):
        # Drain both messages before join, even if the foreground failed.
        self.wait_for_overlap()
        try:
            error = self.reader.recv()
        except EOFError:
            raise RuntimeError("VCF replay stopped without returning a result") from None
        finally:
            self.worker.join()
            code = self.worker.exitcode
            self.worker.close()
        if code:
            raise RuntimeError(f"VCF replay exited with status {code}") from None
        if error is not None:
            raise error from None
        if not self.ready:
            raise RuntimeError("VCF replay did not complete oLAV")


@contextmanager
def _defer_projection_log(staging):
    """Keep even a long stream of speculative diagnostics off the final logs."""
    sources = (logger, get_logger(build_rlav_vcf_streamed_nobuf.__module__))
    with (staging / "projection.jsonl").open("w", encoding="utf-8") as pending:
        def defer(record):
            entry = (record.name, record.levelno, record.getMessage(),
                     getattr(record, "detail_only", False))
            pending.write(json.dumps(entry) + "\n")
            return False

        for source in sources:
            source.addFilter(defer)
        try:
            yield
        finally:
            for source in sources:
                source.removeFilter(defer)


def _commit_projection(staging, out):
    matrices = out / "matrix_results"
    for item in staging.glob("Group_*_matrix.csv"):
        item.replace(matrices / item.name)
    (staging / "rLAV.vcf").replace(out / "rLAV.vcf")


def _emit_projection_log(staging, *, warnings_only=False):
    with (staging / "projection.jsonl").open(encoding="utf-8") as pending:
        for line in pending:
            name, level, message, detail = json.loads(line)
            if not warnings_only or level >= logging.WARNING:
                get_logger(name).log(level, message, extra={"detail_only": detail})


@contextmanager
def _replay(config, single, snps, groups):
    """Overlap the two independent computations after global grouping."""
    threads = config.threads
    first = "Processing non-overlapping LAVs (nLAVs) and generating nLAV.vcf..."
    second = "Processing overlapping LAVs (oLAVs) and generating oLAV.vcf..."
    click.echo(first)
    out = Path(config.output_dir)
    # Never replace an existing output or follow aliases through staging.
    if (threads <= 1 or not groups or any(os.path.lexists(out / name) for name in
            ("nLAV.vcf", "oLAV.vcf", "SNP.vcf", "rLAV.vcf", "matrix_results"))):
        filter_vcf(config, single, snps)
        click.echo(second)
        make_oLAV(config, groups)
        yield _ReplayBudget(threads)
        return

    ctx = mp.get_context("spawn")
    with tempfile.TemporaryDirectory(prefix=".replay-", dir=out) as tmp:
        staging = Path(tmp)
        reader, sender = ctx.Pipe(duplex=False)
        worker = ctx.Process(target=_replay_worker, args=(
            sender, replace(config, output_dir=tmp), single, snps, groups))
        budget = _ReplayBudget(threads, worker, reader, staging)
        with reader:
            with sender:
                worker.start()
            finished = False
            try:
                click.echo(second)
                yield budget
                finished = True
            finally:
                budget.finish()
                for name in ("nLAV", "SNP", "oLAV"):
                    if name == "SNP" and not snps:
                        continue
                    filename = name + ".vcf"
                    (staging / filename).replace(out / filename)
                logger.info("Non-overlapping LAVs(nLAVs) saved at %s", out / "nLAV.vcf")
                if snps:
                    logger.info("SNP VCF file saved at %s", out / "SNP.vcf")
                logger.info("Overlapping LAVs(oLAVs) saved at %s", out / "oLAV.vcf")
                if (staging / "projection.jsonl").exists():
                    log_step("Step 4 Genotype Mapping and VCF Generation")
                    # After successful replay, retain any projection diagnostics
                    # even on failure. Never announce unfinished products.
                    if finished:
                        _commit_projection(staging, out)
                    _emit_projection_log(staging, warnings_only=not finished)


@cli.command("run-all")
@common_options(require_ref=True)
@mafft_option
@exclude_option
@chrom_option
@phase_option
def run_all(vcf: str, ref: str, out: str, threads: int, write_matrix: bool, tr_vcf: str = None, mafft: str = None, exclude=(), chrom_style="strip-chr", phase_qc=False):
    """Execute the complete variant processing pipeline."""
    setup_logging(Path(out) / "run-all.log")
    writedown = write_matrix

    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        logger.info(f"Start time: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        log_thread_info(threads)

        log_step("Step 1 Processing VCF")
        config, result = _read_groups(vcf, ref, out, threads, tr_vcf, chrom_style)
        (grouped_variants_list, single_lav_count, multi_bp, percentage_lav_overlapped,
         single_group, inv_count, variant_count, snp_groups) = result

        active = preflight.plan(grouped_variants_list, exclude)
        config.contigs.write(Path(out) / "contig_map.tsv")
        preflight.preview(active, Path(out) / "run-all.log")
        total_groups = len(active)
        if exclude:
            multi_bp = sum(abs(len(v.ref) - len(v.alt[0])) for g in active for v in g.variants)

        est_time = multi_bp / 3000
        hours, remainder = divmod(est_time, 3600)  
        minutes, _ = divmod(remainder, 60)  
        click.echo(f"Estimated runtime: {int(hours)}:{int(minutes):02d}:00")
        click.echo(click.style("Note: Actual runtime depends on CPU performance.", fg="yellow"))

        with _replay(config, single_group, snp_groups, grouped_variants_list) as budget:
            grouped_variants_dict = {}
            for group in active:
                grouped_variants_dict.setdefault(group.chrom, []).append(group)

            logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

            log_step("Step 1b Generating FASTA")
            fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(
                replace(config, threads=budget()), grouped_variants_dict, total_groups)
            logger.info(f"FASTA file created: {fasta_path}")

            log_step("Step 2 Running Alignments (Hybrid Mode)")
            if tr_vcf:
                logger.info(f"TR Mode Enabled within Alignment Engine. Using DB: {tr_vcf}")

            alignments_config = Config(grouped_variants_file=fasta_path, ref_fasta=ref, output_dir=out, threads=budget(), mafft=mafft)
            alignments_config.contigs = config.contigs
            alignment_results = run_alignments(alignments_config, fasta_path, has_insertion_dict, poly_ins_list, tr_vcf=tr_vcf)

            tr_metadata = _cache_tr_metadata(out, alignment_results)
            preflight.save_plan(out, grouped_variants_list)
            logger.info("Alignments completed.")

            log_step("Step 3 Generating rLAVs")

            workers = _component_workers(budget(), total_groups)
            rLAV_generator(out, has_insertion_dict, workers, tr_metadata=tr_metadata)
            if total_groups:
                logger.info("rLAV matrix generation completed.")

            if budget.staging is not None and budget.wait_for_overlap():
                if not writedown:
                    click.echo("Generating rLAV.vcf in streamed mode...")
                with _defer_projection_log(budget.staging):
                    rLAV_count = _project_groups(out, grouped_variants_list, writedown,
                                                staging=budget.staging)

        if budget.staging is None:
            log_step("Step 4 Genotype Mapping and VCF Generation")
            rLAV_count = _project_groups(out, grouped_variants_list, writedown)
        elif writedown and active:
            click.echo("D, X, and T matrices successfully generated.")
        if phase_qc:
            check_groups(out, grouped_variants_list)
        click.echo("Pipeline execution completed!")

        stats = {
            "Total variants": f"{variant_count:,}",
            "INV count": f"{inv_count:,}",
            "nLAV count": f"{single_lav_count:,}",
            "Excluded SNP count": f"{len(snp_groups)}",
            "Overlapping LAVs": f"{count_overlapping_variants(grouped_variants_list):,}",
            "Overlapping LAVs percentage": f"{percentage_lav_overlapped:.2f}%",
            "Total variant groups": f"{len(grouped_variants_list):,}",
            "Final rLAV count": f"{rLAV_count:,}",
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

    except click.Abort:
        raise
    except InputError as e:
        logger.error("Critical error in run-all: %s", e)
        raise click.Abort() from e
    except Exception as e:
        logger.error(f"Critical error in run-all: {str(e)}", exc_info=True)
        raise click.Abort()


@cli.command("make-rlav")
@common_options(require_ref=True)
def make_rLAV(vcf: str, ref: str, out: str, threads: int, write_matrix: bool, tr_vcf: str = None):
    '''If you already have alignment results and oLAV.vcf, you can make rLAVs by this tag. 
    Ensure the output path remains unchanged.'''
    writedown = write_matrix
    setup_logging(Path(out) / "make-rlav.log")
    start_time = time.time()
    log_step("Step 1 Extracting LAV information")
    
    config = Config(vcf_file=vcf, ref_fasta=ref, output_dir=out, threads=threads, tr_vcf=tr_vcf)

    grouped_variants_list, single_lav_count, \
    _, percentage_lav_overlapped, \
    _, inv_count, variant_count, snp_groups = process_variants(config)

    mapping = Path(out) / "contig_map.tsv"
    if mapping.exists():
        names = {row["input"]: row["output"] for row in csv.DictReader(mapping.read_text().splitlines(), delimiter="\t")}
        for group in grouped_variants_list:
            group.output_chrom = names[group.chrom]
    log_step("Step 2 Converting to VCF format and generating matrices")

    active = preflight.load_plan(out, grouped_variants_list)
    grouped_variants_dict = {}
    for group in active:
        grouped_variants_dict.setdefault(group.chrom, []).append(group)
    total_groups = sum(len(groups) for groups in grouped_variants_dict.values())
    logger.info(f"Overlapping variants grouped: {total_groups:,} groups")

    fasta_path, has_insertion_dict, poly_ins_list = generate_fasta_sequences(config, grouped_variants_dict, total_groups)

    
    tr_metadata = None
    metadata_path = Path(out) / "tr_metadata.json"
    if metadata_path.exists():
        with open(metadata_path, 'r') as f:
            tr_metadata = json.load(f)
        logger.info("Successfully loaded cached TR metadata.")
    
    click.echo("1. Generating rLAV_meta.csv with metadata (positions, reference, and alternate alleles)...")
    
    rLAV_generator(out, has_insertion_dict, threads, tr_metadata=tr_metadata)

    rLAV_count = _project_groups(out, grouped_variants_list, writedown)
    click.echo("Pipeline execution completed!")
    click.echo("All steps completed successfully!")

    stats = {
        "Total variants": f"{variant_count:,}",
        "INV count": f"{inv_count:,}",
        "nLAV count": f"{single_lav_count:,}",
        "Excluded SNP count": f"{len(snp_groups)}",
        "Overlapping LAVs": f"{count_overlapping_variants(grouped_variants_list):,}",
        "Overlapping LAVs percentage": f"{percentage_lav_overlapped:.2f}%",
        "Total variant groups": f"{len(grouped_variants_list):,}",
        "Final rLAV count": f"{rLAV_count:,}"
    }

    end_time = time.time()
    runtime = end_time - start_time
    log_step("Summary")
    log_summary_block(
        cmd=get_clean_command(),
        start=start_time,
        duration=runtime,
        stats=stats)



@cli.command("QC")
@click.option('--vcf', required=True, help='Input VCF file (supports .vcf.gz)')
@click.option('--out', required=True, help='Output directory')
@click.option('--prefix', required=True, help='Output prefix for the filtered VCF')
@click.option('--tr-div', type=float, default=None, help='Exclude variants with TR_DIV >= threshold (e.g. 0.1)')
@click.option('--exclude', type=click.Choice(['STR', 'VNTR', 'TR']), default=None, help='Exclude variants of a specific TR type. TR = STR + VNTR.')
@click.option('--extract', type=click.Choice(['STR', 'VNTR', 'TR']), default=None, help='Extract ONLY variants of a specific TR type. TR = STR + VNTR.')
@click.option('--min-rl', type=int, default=None, help='Minimum Repeat Length (RL) to keep')
@click.option('--max-rl', type=int, default=None, help='Maximum Repeat Length (RL) to keep')
@click.option('--tr-vcf', default=None, help='Optional: Path to TRCompDB VCF. Used to annotate/filter variants that lack TR_TYPE/RL info.')
@click.option('--exclude-homopoly', is_flag=True, default=False, help='Exclude homopolymer variants (where REF and ALT consist of the same single nucleotide)')
def qc_command(vcf, out, prefix, tr_div, exclude, extract, min_rl, max_rl, tr_vcf, exclude_homopoly): 
    """
    Quality Control and Filtering for rLAV VCF.
    ...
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
            max_rl=max_rl,
            tr_vcf_path=tr_vcf,
            exclude_homopoly=exclude_homopoly
        )
        
    except Exception as e:
        logger.error(f"Error in QC: {str(e)}", exc_info=True)
        raise click.Abort()

 
@cli.command("dosage")
@click.option('--vcf', required=True, help='Input VCF file (e.g., oLAV.vcf or rLAV.vcf)')
@click.option('--tr-vcf', required=True, help='Path to TRCompDB VCF index')
@click.option('--out', required=True, help='Output directory')
@click.option('--prefix', required=True, help='Prefix for the output dosage files')
@click.option('--threads', '-t', default=1, type=int, help='Number of threads to use') 
def dosage_command(vcf, tr_vcf, out, prefix, threads):
    """
    Calculate motif dosage and copy number variations for TR loci.
    Write two exact TSV tables. Single-nucleotide substitutions are skipped.
    """
    log_path = Path(out) / f"{prefix}_dosage.log"
    setup_logging(log_path)
    
    try:
        logger.info(f"{'Command:':<5}{get_clean_command()}")
        start_time = time.time()
        
        log_step("Calculating TR Motif Dosage & Copy Number")
        
        run_dosage(
            vcf_path=vcf,
            tr_db_path=tr_vcf,
            out_dir=out,
            prefix=prefix,
            threads=threads,
            log_path=log_path,
        )
        
        end_time = time.time()
        runtime = end_time - start_time
        
        stats = {
            "Threads": threads,
            "Input VCF": os.path.basename(vcf),
            "TR Database": os.path.basename(tr_vcf),
        }
        
        log_step("Summary")
        log_summary_block(
            cmd=get_clean_command(),
            start=start_time,
            duration=runtime,
            stats=stats
        )
        
    except ValueError as e:
        logger.error("Dosage input error: %s", e)
        raise click.Abort() from e
    except Exception as e:
        logger.error(f"Error in dosage module: {str(e)}", exc_info=True)
        raise click.Abort()
