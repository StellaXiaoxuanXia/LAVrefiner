import re
from copy import copy
import os
import click
import pysam
from tqdm import tqdm
from Bio import SeqIO
from pathlib import Path
from typing import List, Dict, Optional, Tuple
from ..exceptions import AlignmentError
from .mafft import parse_fasta, resolve_mafft, run_mafft
from ..utils.logging_utils import get_logger, log_tqdm_summary
from concurrent.futures import ProcessPoolExecutor, as_completed
from ..TR_align.motif_utils import VcfIndexManager, MotifOptimizer
from ..TR_align.alignment_engine import align_lavs_strict_left

logger = get_logger(__name__)

# === Global Cache for Worker Processes ===
_GLOBAL_TR_INDEX = None
_GLOBAL_TR_KEY = None


def initialize_tr_worker(tr_vcf=None, database_id=None):
    """Initialize per-process TR state, including under spawn/forkserver.

    The parent creates the disk cache before starting workers. Forked workers may
    reuse the inherited index; spawned workers load it once from the same file.
    """
    global _GLOBAL_TR_INDEX, _GLOBAL_TR_KEY
    if tr_vcf is None:
        _GLOBAL_TR_INDEX = None
        _GLOBAL_TR_KEY = None
        return
    path = os.path.abspath(tr_vcf)
    if database_id is None:
        database_id = VcfIndexManager.database_id(path)
    key = (path, database_id)
    if _GLOBAL_TR_INDEX is None or _GLOBAL_TR_KEY != key:
        _GLOBAL_TR_INDEX = VcfIndexManager(path, database_id=database_id)
        _GLOBAL_TR_KEY = key

class AlignmentResult:
    def __init__(self, group_id: str, sequences: Dict[str, str], 
                 tr_div: float = None, tr_type: str = None, rl: int = None):
        self.group_id = group_id
        self.sequences = sequences
        self.reference = sequences.get('reference', '')
        self.tr_div = tr_div
        self.tr_type = tr_type
        self.rl = rl

    @property
    def variant_count(self) -> int:
        return len(self.sequences) - 1  # Exclude reference

def read_fasta(fasta_file: str) -> Dict[str, List[str]]:
    """Read a FASTA file and group sequences by group header."""
    sequences = {}
    current_group = None
    with open(fasta_file) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id.startswith("Group"):
                current_group = record.id
                sequences[current_group] = [str(record.seq)]
            elif record.id.startswith("Variant") and current_group:
                sequences[current_group].append(str(record.seq))
    return sequences


def run_tr_core(sequences: List[str], motifs: List[str]) -> Tuple[Dict[str, str], Dict[str, str], float]:
    """
    Perform TR-aware alignment in memory.
    Output: (aligned_strings, aligned_tr_strings, avg_score)
    """
    # 1. Prepare Symbol Map
    symbol_map = {}
    for i, m in enumerate(motifs):
        symbol_map[m] = i

    next_unk_id = -2
    GAP_ID = -1
    id_to_seq_str = {mid: m for m, mid in symbol_map.items()}
    id_to_seq_str[GAP_ID] = "-"

    seq_vectors = {}
    total_ratio = 0.0
    valid_vars = 0
    
    # 2. Decompose Sequences
    for i, seq_str in enumerate(sequences):
        seq_id = f"seq{i}"
        vec = []
        if len(seq_str) > 0:
            segments, score = MotifOptimizer.decompose_structure(seq_str, motifs)

            if i > 0:
                eff_len = max(1, len(seq_str))
                total_ratio += (score / eff_len)
                valid_vars += 1

            for (seg_str, type_id) in segments:
                if type_id >= 0:
                    # Matched segments intentionally normalize to library motifs.
                    vec.append(type_id)
                else:
                    current_id = next_unk_id
                    next_unk_id -= 1 
                    id_to_seq_str[current_id] = seg_str
                    vec.append(current_id)
        
        seq_vectors[seq_id] = vec
    
    # 3. Align Vectors
    aligned_vectors = align_lavs_strict_left(seq_vectors)

    # 4. Reconstruct & Pad
    if not aligned_vectors: return {}, {}, 0.0
    
    seq_ids = list(aligned_vectors.keys())
    ali_len = len(aligned_vectors[seq_ids[0]])
    
    aligned_strings = {sid: "" for sid in seq_ids}
    aligned_tr_strings = {sid: "" for sid in seq_ids}

    for col in range(ali_len):
        # Pass 1: Calc max width for Standard Sequence (ACTG)
        max_w_seq = 0
        for sid in seq_ids:
            token_id = aligned_vectors[sid][col]
            s = "-" if token_id == GAP_ID else id_to_seq_str.get(token_id, "N")
            if s != "-": max_w_seq = max(max_w_seq, len(s))
        if max_w_seq == 0: max_w_seq = 1

        # Pass 2: Calc max width for TR Annotation
        max_w_tr = 0
        col_tr_tokens = {}
        for sid in seq_ids:
            token_id = aligned_vectors[sid][col]
            if token_id == GAP_ID:
                anno = "(-)"
            elif token_id < -1:
                u_num = abs(token_id) - 1
                anno = f"(u{u_num})"
            else:
                anno = f"({token_id})"
            col_tr_tokens[sid] = anno
            max_w_tr = max(max_w_tr, len(anno))

        # Pass 3: Build Strings
        for sid in seq_ids:
            token_id = aligned_vectors[sid][col]
            
            # Standard Output
            s = "-" if token_id == GAP_ID else id_to_seq_str.get(token_id, "N")
            pad_len = max_w_seq - len(s)
            if s == "-":
                aligned_strings[sid] += ("-" * max_w_seq)
            else:
                aligned_strings[sid] += (s + "-" * pad_len)

            # TR Output (IDs only)
            anno = col_tr_tokens[sid]
            pad_len_tr = max_w_tr - len(anno)
            aligned_tr_strings[sid] += (anno + " " * pad_len_tr)

    avg_score = total_ratio / valid_vars if valid_vars > 0 else 0.0
                
    return aligned_strings, aligned_tr_strings, avg_score


def align_group(threads: str, group_name: str, sequences: List[str], align_dir: Path, log_dir: Path, has_insertion: bool, poly_ins_list, config, tr_vcf: str = None,
                contig_name=None) -> AlignmentResult:
    """
    Align a single group.
    """
    output_fasta = align_dir / f"{group_name}_aligned.fasta"
    output_tr_file = align_dir / f"{group_name}_aligned.tr" 
    
    accumulated_scores = []

    try:
        parts = group_name.split('_')
        chrom = contig_name or parts[1]
        pos = int(parts[3])
    except:
        pos = 0
        chrom = "unknown"

    initialize_tr_worker(tr_vcf, getattr(config, "_tr_database_id", None))
    tr_match = None
    
    tr_type = None
    rl = None
    
    if tr_vcf and _GLOBAL_TR_INDEX:
        ref_length = len(sequences[0].replace("-", "")) if sequences else 0
        tr_match = _GLOBAL_TR_INDEX.search_region(chrom, pos, pos + max(1, ref_length) - 1)
        if tr_match:
            _, _, _, motifs = tr_match
            if motifs and len(motifs) > 0:
                first_len = len(motifs[0])
                rl = first_len
                tr_type = "VNTR" if first_len > 6 else "STR"

    final_tr_div = None

    if has_insertion:
        input_fasta = align_dir / f"{group_name}_input_origin.fasta"
        origin_fasta = {f"seq{i}": seq for i, seq in enumerate(sequences)}
        origin_tr_fasta = {f"seq{i}": seq for i, seq in enumerate(sequences)}

        relevant_ins = [item for item in poly_ins_list
                        if item.get('group_name', group_name) == group_name and item['pos'] == pos]
        # Replacing the rightmost slice first keeps all original offsets valid.
        relevant_ins.sort(key=lambda item: item['start'], reverse=True)

        for i, ins in enumerate(relevant_ins):
            slice_seqs = []
            for j in range(len(sequences)):
                s = sequences[j][ins['start']:ins['end']].replace("-", "")
                slice_seqs.append(s)

            use_tr_algo = False
            aligned_slice_dict = {}
            tr_slice_dict = {}
            slice_score = 0.0

            if tr_match:
                _, _, _, motifs = tr_match
                if motifs:
                    try:
                        aligned_slice_dict, tr_slice_dict, slice_score = run_tr_core(slice_seqs, motifs)
                        accumulated_scores.append(slice_score)
                        use_tr_algo = True
                    except Exception as e:
                        logger.warning(f"TR Align failed for {group_name}, fallback to MAFFT: {e}")
                        use_tr_algo = False

            if not use_tr_algo:
                input_sliced = align_dir / f"{group_name}_input_sliced_{i+1}.fasta"
                output_sliced = align_dir / f"{group_name}_aligned_sliced_{i+1}.fasta"

                with open(input_sliced, "w") as f:
                    for j, s in enumerate(slice_seqs):
                        f.write(f">seq{j}\n{s}\n")

                run_mafft(threads, input_sliced, output_sliced, log_dir=log_dir, config=config)
                aligned_slice_dict = parse_fasta(output_sliced)
                tr_slice_dict = aligned_slice_dict

            try:
                for key in origin_fasta:
                    if key in aligned_slice_dict:
                        ori_list = list(origin_fasta[key])
                        ori_list[ins['start']:ins['end']] = list(aligned_slice_dict[key])
                        origin_fasta[key] = "".join(ori_list)
                        
                        ori_tr_list = list(origin_tr_fasta[key])
                        tr_segment = tr_slice_dict.get(key, "")
                        ori_tr_list[ins['start']:ins['end']] = list(tr_segment)
                        origin_tr_fasta[key] = "".join(ori_tr_list)
                        
            except Exception as e:
                click.echo(f"Warning: Stitching failed in {group_name}: {e}")

        if accumulated_scores:
            final_tr_div = sum(accumulated_scores) / len(accumulated_scores)

        with open(output_fasta, "w") as f:
            for idx in range(len(sequences)):
                sid = f"seq{idx}"
                if sid in origin_fasta:
                    f.write(f">{sid}\n{origin_fasta[sid]}\n")
        
        if tr_type:
            with open(output_tr_file, "w") as f:
                for idx in range(len(sequences)):
                    sid = f"seq{idx}"
                    if sid in origin_tr_fasta:
                        f.write(f">{sid}\n{origin_tr_fasta[sid]}\n")
    else:
        with open(output_fasta, "w") as f:
            for i, seq in enumerate(sequences):
                f.write(f">seq{i}\n{seq}\n")
        

    aligned_sequences = {}
    if output_fasta.exists():
        with open(output_fasta) as f:
            current_id = None
            current_seq = []
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    if current_id:
                        aligned_sequences[current_id] = "".join(current_seq)
                    current_id = line[1:].strip()
                    current_seq = []
                else:
                    current_seq.append(line)
            if current_id:
                aligned_sequences[current_id] = "".join(current_seq)

    if len(aligned_sequences) != len(sequences):
        raise AlignmentError(f"Sequence count changed during alignment of {group_name}.")
    if len({len(seq) for seq in aligned_sequences.values()}) > 1:
        raise AlignmentError(f"Unequal aligned sequence lengths in {group_name}.")
    # Motif alignment intentionally rewrites matched segments to standard motifs.
    # Only require raw-base identity when no motif normalization was performed.
    if not accumulated_scores:
        for i, original in enumerate(sequences):
            if aligned_sequences[f"seq{i}"].replace("-", "") != original.replace("-", ""):
                raise AlignmentError(f"Alignment changed the bases of {group_name}/seq{i}.")

    return AlignmentResult(
        group_id=group_name,
        sequences=aligned_sequences,
        tr_div=final_tr_div,
        tr_type=tr_type, 
        rl=rl            
    )

def run_alignments(config, fasta_file: str, has_insertion_dict: Dict[str, bool], poly_ins_list, tr_vcf: str = None) -> List[AlignmentResult]:
    """
    Run alignments for all groups using MAFFT or TR-Motif aligner.
    """
    group_sequences = read_fasta(fasta_file)

    align_dir = Path(config.output_dir) / "alignment_results"
    log_dir = Path(config.output_dir) / "alignment_error_logs"
    align_dir.mkdir(parents=True, exist_ok=True)

    ordered_items = list(group_sequences.items())
    ordered_items.sort(key=lambda x: len(x[1]) * len(x[1][0]), reverse=True)
    total = len(ordered_items)
    results = [None] * total

    # Resolve once on the worker host. A TR-only run can proceed without MAFFT.
    if poly_ins_list or config.mafft is not None:
        try:
            config._mafft_launcher, origin = resolve_mafft(config.mafft)
            logger.info("MAFFT launcher (%s): %s", origin, config._mafft_launcher)
        except AlignmentError:
            if config.mafft is not None or not tr_vcf:
                raise
            config._mafft_launcher = None  # Recheck only if a slice needs MAFFT.

    # Build a missing disk cache once, before workers can race to create it.
    # Pin the annotation snapshot once for the whole pool, not once per group.
    config = copy(config)
    # Only send the current contig to each worker, even with many scaffolds.
    contigs = config.contigs
    config.contigs = None
    names = {c.token: name for name, c in contigs.by_name.items()} if contigs else {}
    config._tr_database_id = VcfIndexManager.database_id(tr_vcf) if tr_vcf else None
    initialize_tr_worker(tr_vcf, config._tr_database_id)
    failures = []
    with ProcessPoolExecutor(
        max_workers=max(1, min(config.threads, total)),
        initializer=initialize_tr_worker,
        initargs=(tr_vcf, config._tr_database_id),
    ) as executor, tqdm(
        total=total, desc="Processed Groups", unit='groups'
    ) as pbar:
        futures = {
            executor.submit(
                align_group,
                config.threads,
                ordered_items[idx][0],
                ordered_items[idx][1],
                align_dir,
                log_dir,
                has_insertion_dict.get(ordered_items[idx][0], False),
                poly_ins_list,
                config,
                tr_vcf,
                names.get(ordered_items[idx][0].split("_")[1]),
            ): idx
            for idx in range(total)
        }

        for future in as_completed(futures):
            idx = futures[future]
            group_name = ordered_items[idx][0]
            try:
                res = future.result()
                results[idx] = res
            except Exception as e:
                failures.append((group_name, str(e)))
                if not log_dir.exists():
                    log_dir.mkdir(parents=True, exist_ok=True)
                with open(log_dir / f"{group_name}_error.log", "a") as log_file:
                    log_file.write(f"Alignment failed for {group_name}: {str(e)}\n")
            finally:
                pbar.update(1)

    pbar.close()
    log_tqdm_summary(pbar, logger)
    if failures:
        details = "; ".join(f"{name}: {error}" for name, error in failures)
        raise AlignmentError(f"Alignment failed for {len(failures)} group(s): {details}")
    
    fasta_path = Path(config.output_dir) / "variants_pre_aligned.fasta"
    fasta_path.unlink(missing_ok=True)

    return results
