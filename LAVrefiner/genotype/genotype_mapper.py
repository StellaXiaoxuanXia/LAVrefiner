# === Standard library ===
import os
import re
import sys
import ast
import csv
import io
import time
from contextlib import ExitStack
from pathlib import Path
from typing import List, Tuple, Optional

# === Third-party libraries ===
import numpy as np
import pandas as pd
import pysam
from tqdm import tqdm

# === Project modules ===
from ..utils.logging_utils import get_logger
from .projection import BATCH_MIN, Projector, unphased_dosage


logger = get_logger(__name__)
csv.field_size_limit(sys.maxsize)


def yes_no_to_bool(value):
    return value.strip().lower() in ['yes', 'y', 'true', '1']


def compute_t_matrix(output_dir: str):
    """Legacy dosage-only calculation. The CLI uses the source GT and PS."""
    output_dir = os.path.abspath(output_dir)
    files = os.listdir(output_dir)

    d_files = sorted([f for f in files if re.match(r'Group_\d+_\d+_\d+_D_matrix\.csv', f)])
    x_files = sorted([f for f in files if re.match(r'Group_\d+_\d+_\d+_X_matrix\.csv', f)])

    if len(d_files) != len(x_files):
        logger.warning("Warning: D_matrix and X_matrix file counts do not match.")
        return

    for gi, (d_file, x_file) in enumerate(zip(d_files, x_files), 1):

        df_d = pd.read_csv(os.path.join(output_dir, d_file), memory_map=True)

        df_x = pd.read_csv(os.path.join(output_dir, x_file), memory_map=True)

        d_data = df_d.iloc[:, 1:].to_numpy(dtype=np.int64, copy=False)  # (r, m)
        x_data = df_x.iloc[:, 1:].to_numpy(dtype=np.int64, copy=False)  # (r, n)

        t_matrix = unphased_dosage(d_data, x_data)  # (m, n)

        row_names = list(df_d.columns[1:])
        col_names = list(df_x.columns[1:])
        first_column_name = df_x.columns[0]

        out_path = os.path.join(output_dir, d_file.replace("_D_matrix.csv", "_T_matrix.csv"))

        f = open(out_path, "w", newline="", buffering=4*1024*1024)
        header = first_column_name + "," + ",".join(col_names) + "\n"
        f.write(header)

        try:
            for i, rname in enumerate(row_names):
                f.write(rname)
                f.write(",")
                # key:
                t_matrix[i, :].tofile(f, sep=",", format="%d")
                f.write("\n")
        finally:
            f.close()


def load_encoded_gt_from_matrix_dir(out_dir: str):
    matrix_dir = Path(out_dir) / "matrix_results"

    # Collect all T matrices files
    t_matrix_files = sorted(
        [f for f in matrix_dir.glob("*T_matrix.csv")],
        key=lambda f: (int(f.name.split("_")[1]), int(f.name.split("_")[2]))
    )

    sample_names = []
    gt_buffer = []

    # def encode function
    def encode_line(line, skip_first_col=True):
        parts = line.strip().split(",")
        if skip_first_col:
            parts = parts[1:]
        converted = []
        for val in parts:
            try:
                val = int(val)
                if val == 0:
                    converted.append("0/0")
                elif val == 1:
                    converted.append("1/0")
                elif val >= 2:
                    converted.append("1/1")
                else:
                    converted.append("./.")
            except:
                converted.append("./.")
        return converted

    for idx, file in enumerate(t_matrix_files):
        with open(file, "r") as fin:
            for line_num, line in enumerate(fin):
                if idx == 0 and line_num == 0:
                    # Get the first file's header (sample names)
                    parts = line.strip().split(",")
                    sample_names = parts[1:]  # Drop first column
                    continue
                if line_num == 0:
                    continue  # Other files drop first row
                gt_buffer.append(encode_line(line))
    
    rLAV_count = len(gt_buffer)

    return rLAV_count, sample_names, gt_buffer


def vcf_generate_from_gt(meta_csv_file: str, output_vcf_file: str, sample_names: list,
                         gt_buffer: list, source_vcf: str = None):

    vcf_data = []
    with open(meta_csv_file, newline='') as f_meta:
        reader = list(csv.DictReader(f_meta))
        for index, row in enumerate(reader):
            try:
                group_name = row["group_name"]
                group_parts = group_name.split("_")
                chrom = group_parts[1]
                meta_data = ast.literal_eval(row["meta_array"])
                pos = meta_data.get("pos")
                ref = meta_data.get("ref")
                alt = meta_data.get("alt")
                
                info_list = ["TYPE=rLAV"]
                if "TR_DIV" in meta_data:
                    score = meta_data["TR_DIV"]
                    info_list.append(f"TR_DIV={float(score):.4f}")
                if "TR_TYPE" in meta_data:
                    info_list.append(f"TR_TYPE={meta_data['TR_TYPE']}")
                if "RL" in meta_data:
                    info_list.append(f"RL={meta_data['RL']}")
                
                info_str = ";".join(info_list)

                vcf_data.append([chrom, pos, group_name, ref, alt, ".", ".", info_str, "GT"])
            except Exception as e:
                raise ValueError(f"Invalid rLAV metadata at row {index}: {e}") from e

    if len(vcf_data) != len(gt_buffer):
        raise ValueError("rLAV metadata and genotype row counts do not match.")
    if any(len(row) != len(sample_names) for row in gt_buffer):
        raise ValueError("Genotype column count does not match sample names.")

    with open(output_vcf_file, "w", newline='') as fout:
        fout.write("##fileformat=VCFv4.2\n")
        if source_vcf:
            with pysam.VariantFile(source_vcf) as source:
                for contig in source.header.contigs.values():
                    length = f",length={contig.length}" if contig.length else ""
                    fout.write(f"##contig=<ID={contig.name}{length}>\n")
        else:
            for chrom in sorted({row[0] for row in vcf_data}, key=int):
                fout.write(f"##contig=<ID={chrom}>\n")
        
        cmd_str = " ".join(sys.argv)
        date_str = time.ctime()
        fout.write(f'##LAVrefiner_Command={cmd_str}; Date={date_str}\n')
        
        fout.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant Type">\n')
        fout.write('##INFO=<ID=TR_DIV,Number=1,Type=Float,Description="Motif divergence for TR variants (0=perfect, higher=more divergent)">\n')
        fout.write('##INFO=<ID=TR_TYPE,Number=1,Type=String,Description="Tandem Repeat Type: STR (<=6bp) or VNTR (>6bp)">\n')
        fout.write('##INFO=<ID=RL,Number=1,Type=Integer,Description="Repeat Unit Length">\n')
        fout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        
        header_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
        fout.write("\t".join(header_cols + sample_names) + "\n")

        for idx, row in enumerate(vcf_data):
            gt_line = gt_buffer[idx]
            fout.write("\t".join(map(str, row + gt_line)) + "\n")

    logger.info(f"{output_vcf_file} made successfully.")


def build_rlav_vcf(vcf_dir: str,
                  output_dir: str,
                  meta_csv_file: str,
                  output_vcf_file: str,
                  writedown: bool = False):
    return build_rlav_vcf_streamed_nobuf(vcf_dir, output_dir, meta_csv_file, output_vcf_file,
                                        write_matrix=writedown)


def _dfile_sort_key_true_style(fname: str) -> Tuple[int, int, int, str]:
    """
    Sort D matrix files by (chrom, group_number, pos, fname).
    """
    m = re.match(r'Group_(\d+)_(\d+)_(\d+)_D_matrix\.csv', fname)
    if not m:
        return (10**9, 10**9, 10**9, fname)
    chrom, group_number, pos = map(int, m.groups())
    return (chrom, group_number, pos, fname)


def _write_header(out, vcf, samples, d_files):
    out.write("##fileformat=VCFv4.2\n")
    contigs = dict.fromkeys(vcf.header.contigs)
    for d in d_files:
        contigs.setdefault(d.split("_")[1], None)
    for name in contigs:
        length = vcf.header.contigs[name].length if name in vcf.header.contigs else None
        suffix = f",length={length}" if length else ""
        out.write(f"##contig=<ID={name}{suffix}>\n")
    out.write(f"##LAVrefiner_Command={' '.join(sys.argv)}; Date={time.ctime()}\n")
    out.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant Type">\n')
    out.write('##INFO=<ID=TR_DIV,Number=1,Type=Float,Description="Motif divergence">\n')
    out.write('##INFO=<ID=TR_TYPE,Number=1,Type=String,Description="Tandem repeat type">\n')
    out.write('##INFO=<ID=RL,Number=1,Type=Integer,Description="Repeat unit length">\n')
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        cols.extend(["FORMAT", *samples])
    out.write("\t".join(cols) + "\n")


def _check_deletion(meta, sources, name):
    ref, alt = meta["ref"], meta["alt"]
    if len(ref) <= 1 or len(alt) != 1 or not sources:
        return
    for v in sources:
        if len(v.ref) > 1 and len(v.alt[0]) == 1:
            offset = int(meta["pos"]) - v.start
            if offset < 0 or v.ref[offset:offset + len(ref)].upper() != ref.upper():
                raise ValueError(f"{name}: REF outside source DEL at input row {v.source_row}")


def _matrix_header(samples):
    """Serialize the sample names once, including CSV quoting and the newline."""
    buf = io.StringIO(newline="")
    csv.writer(buf, lineterminator="\n").writerow(["_", *samples])
    return buf.getvalue()[1:]


_DOSE_FIELDS = np.array([b",0", b",1", b",2"], dtype="S2")


def _matrix_file(stack, folder, name, header, loc):
    handle = stack.enter_context((folder / name).open("w", newline=""))
    handle.write(loc + header)
    writer = csv.writer(handle, lineterminator="\n")

    def write_row(label, values):
        if (len(values) >= BATCH_MIN and label.isalnum() and
                values.min() >= 0 and values.max() <= 2):
            handle.write(label + _DOSE_FIELDS[values].tobytes().decode("ascii") + "\n")
        else:
            writer.writerow([label, *values.tolist()])
    return write_row


def _group_records(records, group, chrom, pos, variants, source_rows):
    """Check each source against D order before decoding it, one record at a time."""
    for i, row in enumerate(source_rows):
        rec = next(records, None)
        if rec is None or rec.chrom != chrom or (i == 0 and rec.pos != int(pos)):
            raise ValueError(f"{group}: oLAV row {i+1} out of order")
        if variants is not None:
            v = variants[i]
            if v.start != rec.pos:
                raise ValueError(f"{group}: mismatched oLAV input row {row}")
            if not any(a.startswith("<") for a in rec.alts or ()):
                if rec.ref != v.ref or list(rec.alts or ()) != list(v.alt):
                    raise ValueError(f"{group}: mismatched alleles at row {row}")
        yield rec


def _report_cells(group, name, sources, calls, counts):
    for label, mask in (("PHASE_CONFLICT", calls.conflict), ("DOSAGE_CAPPED", calls.capped)):
        if not mask.any():
            continue
        counts[label] += int(mask.sum())
        raw, sizes = np.unique(calls.raw[mask], return_counts=True)
        for dose, size in zip(raw, sizes):
            logger.warning("[%s] group=%s rLAV=%s source_rows=%s raw_dosage=%d affected_cells=%d",
                           label, group, name, ",".join(map(str, sources)), dose, size,
                           extra={"detail_only": True})


def _warn_projection(counts, log_path):
    """Emit one summary for the actions taken, omitting zero counts."""
    masked, capped = counts["PHASE_CONFLICT"], counts["DOSAGE_CAPPED"]
    lines = []
    if masked:
        subject = "genotype was" if masked == 1 else "genotypes were"
        lines.extend([
            f"{masked:,} rLAV {subject} set to missing (./.)",
            "because ALT dosage exceeded 1 on a single haplotype.",
        ])
    if capped:
        noun, verb = ("genotype", "was") if capped == 1 else ("genotypes", "were")
        lines.extend([
            f"{capped:,} rLAV {noun} with unresolved phase",
            f"exceeded the diploid dosage limit of 2 and {verb} capped at 2.",
        ])
    if lines:
        lines.extend(["Please check input genotypes and phasing quality.",
                      f"Details: {log_path.resolve()}"])
        logger.warning("WARNING  %s", "\n         ".join(lines))


def build_rlav_vcf_streamed_nobuf(vcf_dir: str,
                                 output_dir: str,
                                 meta_csv_file: str,
                                 output_vcf_file: str,
                                 strict_meta_group_check: bool = True,
                                 SAMPLE_CHUNK: int = 4096, *,
                                 write_matrix=False, groups=None, staging=None) -> Tuple[int, List[str]]:
    """Stream oLAV in D order. The same projection feeds VCF and optional T."""
    folder = Path(output_dir)
    d_files = [p.name for p in folder.glob("Group_*_D_matrix.csv")]
    if groups is not None:
        expected = [g.name + "_D_matrix.csv" for g in groups if not g.excluded]
        if set(expected) != set(d_files):
            raise ValueError("D matrix names differ from input groups. Use a fresh output directory.")
        d_files = expected
    else:
        d_files.sort(key=_dfile_sort_key_true_style)
    counts = {"PHASE_CONFLICT": 0, "DOSAGE_CAPPED": 0}
    total = ordinal = 0
    source = staging if staging is not None else Path(vcf_dir)
    target = staging if staging is not None else folder
    destination = staging / "rLAV.vcf" if staging is not None else output_vcf_file
    with pysam.VariantFile(str(source / "oLAV.vcf")) as vcf, \
            open(meta_csv_file, newline="") as metadata, open(destination, "w") as out:
        samples = list(vcf.header.samples)
        _write_header(out, vcf, samples, d_files if groups is None else [])
        matrix_header = _matrix_header(samples) if write_matrix and d_files else None
        records, reader = iter(vcf), csv.DictReader(metadata)
        entries = groups if groups is not None else [None] * len(d_files)
        for gi, entry in enumerate(tqdm(entries, desc="Genotyping rLAV", unit="group")):
            if entry is None:
                dname = d_files[gi]
                group = dname[:-len("_D_matrix.csv")]
                _, chrom, number, pos = group.split("_")
            else:
                group, chrom, pos = entry.name, entry.output_chrom, entry.start
                dname = group + "_D_matrix.csv"
                if entry.excluded:
                    for _ in _group_records(records, group, chrom, pos, entry.variants,
                                            (v.source_row for v in entry.variants)):
                        pass
                    continue
            frame = pd.read_csv(folder / dname, index_col=0)
            if not frame.isin([0, 1]).all().all() or frame.empty:
                raise ValueError(f"{group}: invalid D matrix")
            d = frame.to_numpy(dtype=np.int8)
            variants = groups[gi].variants if groups is not None else None
            if variants is not None and len(variants) != len(d):
                raise ValueError(f"{group}: different D and oLAV row counts")
            if list(frame.index) != [f"seq{i+1}" for i in range(len(d))]:
                raise ValueError(f"{group}: unexpected D row order")
            source_rows = ([v.source_row for v in variants] if variants is not None
                           else range(ordinal + 1, ordinal + 1 + len(d)))
            ordinal += len(d)
            rows = _group_records(records, group, chrom, pos, variants, source_rows)
            project = Projector(rows, len(samples), row_count=len(d))
            with ExitStack() as stack:
                if write_matrix:
                    loc = f"{chrom}_{pos}"
                    x = _matrix_file(stack, target, group + "_X_matrix.csv", matrix_header, loc)
                    t = _matrix_file(stack, target, group + "_T_matrix.csv", matrix_header, loc)
                    for i, label in enumerate(frame.index):
                        x(label, project.x[i])
                for k, label in enumerate(frame.columns):
                    row = next(reader, None)
                    if not row or (strict_meta_group_check and
                                   (label != f"rLAV{k+1}" or row["group_name"] != group + "_" + label)):
                        raise ValueError(f"{group}: D and metadata disagree at column {k+1}")
                    name = row["group_name"]
                    meta = ast.literal_eval(row["meta_array"])
                    idx = np.flatnonzero(d[:, k])
                    if variants is not None:
                        _check_deletion(meta, [variants[i] for i in idx], name)
                    calls = project.column(idx, SAMPLE_CHUNK)
                    _report_cells(group, name, [source_rows[i] for i in idx], calls, counts)
                    if write_matrix:
                        t(label, calls.dosage)
                    info = ["TYPE=rLAV"]
                    if "TR_DIV" in meta:
                        info.append(f"TR_DIV={float(meta['TR_DIV']):.4f}")
                    info.extend(f"{key}={meta[key]}" for key in ("TR_TYPE", "RL") if key in meta)
                    fields = [chrom, str(meta["pos"]), name, meta["ref"], meta["alt"], ".", ".", ";".join(info)]
                    if samples:
                        fields.append(calls.vcf_fields())
                    out.write("\t".join(fields) + "\n")
                    total += 1
                    del calls, fields
            del project
        if next(records, None) is not None or next(reader, None) is not None:
            raise ValueError("Unused oLAV records or rLAV metadata after D projection")
    _warn_projection(counts, Path(vcf_dir) / "pipeline_error.log")
    logger.info(f"rLAV.vcf written: {output_vcf_file}")
    return total, samples
