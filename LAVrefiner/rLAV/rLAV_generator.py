import os
import re
import csv
import numpy as np
import pandas as pd
from Bio import SeqIO
from tqdm import tqdm
from pathlib import Path
from collections import OrderedDict, deque
from contextlib import nullcontext
from ..contigs import token_order
from ..utils.logging_utils import get_logger, log_tqdm_summary
from concurrent.futures import ThreadPoolExecutor

logger = get_logger(__name__)

def save_D_matrix(D, seq_ids, lav_ids_full, out_path):
    lav_ids = [x.split("_")[-1] for x in lav_ids_full]
    df = pd.DataFrame(D, columns=lav_ids)
    df.insert(0, "lav_id", seq_ids) 
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    df.to_csv(out_path, index=False)

# === Encoding Map ===
base_map = {"-": 0, "A": 1, "a": 1, "T": 2, "t": 2, "C": 3, "c": 3, "G": 4, "g": 4, "N": 5, "n": 5}
reverse_map = {0: "-", 1: "A", 2: "T", 3: "C", 4: "G", 5: "N"}

def encode_sequence(seq):
    return np.array([base_map.get(base.upper(), 5) for base in seq], dtype=int)

def num_to_base(n):
    return reverse_map.get(n, "-")

# === FASTA Input Utilities ===


def parse_filename_metadata(filename):
    pattern = r"Group_([A-Za-z0-9]+)_(\d+)_(\d+)_aligned\.fasta"
    match = re.search(pattern, filename)
    if match:
        return {
            "chrom": match.group(1),
            "group_num": int(match.group(2)),
            "pos": int(match.group(3))
        }
    return None

def list_aligned_fasta_files(folder):
    aligned_files = []
    if not os.path.exists(folder):
        return []
    for fname in os.listdir(folder):
        if fname.endswith("_aligned.fasta"):
            full_path = os.path.join(folder, fname)
            meta = parse_filename_metadata(fname)
            if meta:
                aligned_files.append({"path": full_path, "meta": meta})
    return aligned_files

def preload_fasta_files(file_infos):
    in_memory_data = []
    for file_info in file_infos:
        records = list(SeqIO.parse(file_info["path"], "fasta"))
        info_copy = file_info.copy()
        info_copy["records"] = records
        in_memory_data.append(info_copy)
    return in_memory_data

# === Block Construction Utilities ===
def is_rank1_block(mat):
    if np.all(mat == 0): return False
    return np.linalg.matrix_rank(mat) == 1

def is_rank1_pair(col1, col2):
    return np.linalg.matrix_rank(np.stack([col1, col2], axis=1)) == 1

def find_blocks_with_rank(matrix, window=10):
    blocks = []
    i = 0
    while i < matrix.shape[1]:
        if np.all(matrix[:, i] == 0):
            blocks.append((i, i))
            i += 1
            continue
        end = min(i + window, matrix.shape[1])
        submat = matrix[:, i:end]
        if is_rank1_block(submat):
            blocks.append((i, end - 1))
            i = end
        else:
            start = i
            i += 1
            while i < matrix.shape[1]:
                if np.all(matrix[:, i] == 0):
                    blocks.append((start, i - 1))
                    blocks.append((i, i))
                    i += 1
                    break
                if not is_rank1_pair(matrix[:, i - 1], matrix[:, i]):
                    blocks.append((start, i - 1))
                    start = i
                i += 1
            else:
                if start < matrix.shape[1]:
                    blocks.append((start, matrix.shape[1] - 1))
    return blocks

def find_blocks_mask_based(matrix):
    mask = matrix != 0  
    is_rank1 = np.all(mask[:, :-1] == mask[:, 1:], axis=0) 
    blocks = []
    start = 0
    for i, related in enumerate(is_rank1):
        if not related:
            blocks.append((start, i))
            start = i + 1
    blocks.append((start, matrix.shape[1] - 1)) 
    return blocks

def smart_split_by_row_patterns(mat):
    unique_patterns, inverse_indices = np.unique(mat, axis=0, return_inverse=True)
    sub_matrices = []
    for idx in range(unique_patterns.shape[0]):
        mask = inverse_indices.reshape(-1) == idx
        sub_mat = np.zeros_like(mat)
        sub_mat[mask] = mat[mask]
        if np.any(sub_mat != 0):
            sub_matrices.append(sub_mat)
    return sub_matrices


def extract_blocks_with_split(matrix, blocks, start_index_shift=True):
    expanded, new_blocks = [], []
    for start, end in blocks:
        mat = matrix[:, start : end + 1]
        if np.unique(mat, axis=0).shape[0] <= 2:
            expanded.append(mat)
            new_blocks.append((start, end))
        else:
            sub_mats = smart_split_by_row_patterns(mat)
            for i, submat in enumerate(sub_mats):
                new_start = start + i * mat.shape[1] if start_index_shift else start
                new_end = new_start + mat.shape[1] - 1
                expanded.append(submat)
                new_blocks.append((new_start, new_end))
    return expanded, new_blocks


# === Matrix and Metadata Construction ===
def convert(row):
    return "".join([num_to_base(x) for x in row if x != 0])


def build_D_and_meta(expanded_mats, coords=None):
    D_cols, metas = [], []
    ref_prefix, pos, pos_buffer = "", 0, 0
    for i, mat in enumerate(expanded_mats):
        first_col = mat[:, 0]
        last_col = mat[:, -1]
        if i == 0:
            ref_prefix = num_to_base(last_col[0])
            continue
        d_col = (first_col != 0).astype(int) if first_col[0] == 0 else (first_col == 0).astype(int)
        row_idx = np.where(d_col == 1)[0]
        if len(row_idx) == 0:
            continue
        D_cols.append(d_col[:, None])
        ref = ref_prefix + convert(mat[0])
        alt = ref_prefix + convert(mat[row_idx[0]])
        pos_buffer = pos
        if last_col[0] != 0:
            ref_prefix = num_to_base(last_col[0])
            pos += mat.shape[1]
        meta = {"pos": pos_buffer, "ref": ref, "alt": alt}
        if coords is not None:
            first, last = coords[i]
            meta["ALN_RANGE"] = [f"{first + 1}-{last + 1}"]
        metas.append(meta)

    if not D_cols:
        return np.empty((expanded_mats[0].shape[0] - 1, 0), dtype=int), []
    D = np.hstack(D_cols)[1:, :]
    return D, metas


def merge_rlav_by_pos_and_mask(D: np.ndarray, metas: list):
    """
    Merge adjacent rLAVs that share the same genotype mask.
    Crucial for TRs: CAG -> merges C, A, G columns into one.
    """
    if D.size == 0 or len(metas) == 0:
        return D, metas

    # Group by POS first (usually adjacent columns from one block share a pos buffer in build_D_and_meta)
    pos_to_cols = OrderedDict()
    for j, m in enumerate(metas):
        p = int(m["pos"])
        pos_to_cols.setdefault(p, []).append(j)

    keep_cols = []
    metas_new = []

    for p in sorted(pos_to_cols.keys()):
        cols = pos_to_cols[p]
        # Group by Mask within the same pos
        mask_groups = OrderedDict()
        for j in cols:
            mask = tuple(int(x) for x in D[:, j].tolist())
            mask_groups.setdefault(mask, []).append(j)

        for mask, js in mask_groups.items():
            js_sorted = sorted(js)
            j0 = js_sorted[0]
            merged_ref = metas[j0]["ref"]
            merged_alt = metas[j0]["alt"]
            # Concatenate ALTs
            for j in js_sorted[1:]:
                aj = metas[j]["alt"]
                merged_alt += aj[1:] if len(aj) > 0 else ""
            keep_cols.append(j0)
            meta = {"pos": p, "ref": merged_ref, "alt": merged_alt}
            if "ALN_RANGE" in metas[j0]:
                meta["ALN_RANGE"] = [r for j in js_sorted for r in metas[j]["ALN_RANGE"]]
            metas_new.append(meta)

    D_new = D[:, keep_cols] if len(keep_cols) > 0 else D
    return D_new, metas_new


def _del(m):
    return len(m["ref"]) > 1 and m["alt"] == m["ref"][:1]


def _ins(m):
    return len(m["alt"]) > 1 and m["ref"] == m["alt"][:1]


def _can_join(D, metas, ref, left, right):
    """Both flanks must describe the same deletion across insertion-only gaps."""
    a, b = metas[left], metas[right]
    if (right <= left + 1 or a["pos"] + len(a["ref"]) - 1 != b["pos"]
            or a["ref"][-1] != b["ref"][0]
            or not np.array_equal(D[:, left], D[:, right])):
        return False
    # Alignment ranges are 1-based inclusive. There must be no reference
    # base, intervening deletion or shared input row inside the gap.
    end = int(a["ALN_RANGE"][-1].split("-")[1])
    start = int(b["ALN_RANGE"][0].split("-")[0]) - 1
    if start <= end or ref[end:start].strip("-"):
        return False
    for j in range(left + 1, right):
        ins = metas[j]
        if (not _ins(ins) or ins["pos"] != b["pos"] or (D[:, j] & D[:, left]).any()):
            return False
        for span in ins["ALN_RANGE"]:
            lo, hi = map(int, span.split("-"))
            if not end < lo <= hi <= start:
                return False
    return True


def join_split_deletions(D, metas, ref):
    """Preserve the first column's position and mask. Never add dosage twice.

    The optional third result gives the old zero-based columns of each new
    component. None denotes the identity mapping for the entire group.
    """
    if len(metas) < 3 or "-" not in ref:
        return D, metas, None
    previous = None
    chains = {}
    for j, meta in enumerate(metas):
        if not _del(meta):
            continue
        if previous is not None and _can_join(D, metas, ref, previous, j):
            chains.setdefault(first, [first]).append(j)
        else:
            first = j
        previous = j
    if not chains:
        return D, metas, None
    removed = {j for js in chains.values() for j in js[1:]}
    keep, output, origins = [], [], []
    for j, m in enumerate(metas):
        if j in removed:
            continue
        keep.append(j)
        js = chains.get(j, [j])
        origins.append(js)
        if len(js) > 1:
            m = dict(m, ref=m["ref"] + "".join(metas[k]["ref"][1:] for k in js[1:]),
                     ALN_RANGE=[s for k in js for s in metas[k]["ALN_RANGE"]])
        output.append(m)
    return D[:, keep], output, origins


def process_fasta_in_memory(file_info, has_insertion_dict, tr_group_set):
    return _components(file_info, has_insertion_dict, tr_group_set)[:3]


def _components(file_info, has_insertion_dict, tr_group_set):
    records = file_info.get("records")
    if records is None:
        with open(file_info["path"]) as f:
            records = list(SeqIO.parse(f, "fasta"))
    if len(records) < 2 or any(r.id != f"seq{i}" for i, r in enumerate(records)):
        raise ValueError("Missing or disordered alignment rows")
    pos_prefix = file_info["meta"]["pos"]
    fasta_path = file_info["path"]
    group_name = re.sub(r"_aligned\.fasta$", "", os.path.basename(fasta_path))

    is_tr = group_name in tr_group_set
    has_insertion = has_insertion_dict.get(group_name, False)

    should_merge = has_insertion or is_tr

    seqs = [str(rec.seq) for rec in records]
    matrix = np.vstack([encode_sequence(seq) for seq in seqs])

    blocks = find_blocks_with_rank(matrix) if should_merge else find_blocks_mask_based(matrix)

    expanded_mats, coords = extract_blocks_with_split(matrix, blocks, start_index_shift=False)

    D, metas = build_D_and_meta(expanded_mats, coords)

    for m in metas:
        m["pos"] += pos_prefix

    if should_merge:
        D, metas = merge_rlav_by_pos_and_mask(D, metas)

    D, metas, origins = join_split_deletions(D, metas, seqs[0])
    if not metas:
        raise ValueError(f"No rLAV components in {group_name}")
    if any(a["pos"] > b["pos"] for a, b in zip(metas, metas[1:])):
        raise ValueError(f"Out-of-order rLAV positions in {group_name}")
    return os.path.basename(fasta_path), metas, D, origins


# === Output & Main Pipeline ===

def save_meta_csv(meta_list, out_path):
    meta_tuples = [(item["group_name"], item["meta_array"]) for item in meta_list]
    
    def sort_key(x):
        gname = x[0]
        m = re.search(r'Group_([A-Za-z0-9]+)_(\d+)_(\d+)_rLAV(\d+)', gname)
        if m:
            chrom = token_order(m[1])
            idx, pos, rlav_i = map(int, m.groups()[1:])
            return (chrom, idx, pos, rlav_i)
        return (999, 999, 999, 999)

    meta_tuples.sort(key=sort_key)
    sorted_meta = [{"group_name": g, "meta_array": str(m)} for g, m in meta_tuples]
    df = pd.DataFrame(sorted_meta, columns=["group_name", "meta_array"])
    df.to_csv(out_path, index=False)

def rLAV_generator(out: str, has_insertion_dict: dict, threads: int = 16,
                   tr_metadata: dict = None, *, debug_id_map: bool = False):
    """Generate groups in numeric order. Enable debug_id_map to trace DEL joins internally."""
    matrix_dir = Path(out) / "matrix_results"
    matrix_dir.mkdir(parents=True, exist_ok=True)
    folder = Path(out) / "alignment_results"
    tr_metadata = tr_metadata or {}
    tr_groups = set(tr_metadata)
    pending = deque()
    meta_path = Path(out) / "rLAV_meta.csv"
    map_path = Path(out) / "rLAV_id_map.tsv"
    with meta_path.open("w", newline="") as f, \
            (map_path.open("w", newline="") if debug_id_map else nullcontext()) as mapping, \
            ThreadPoolExecutor(max_workers=threads) as executor, \
            tqdm(total=len(has_insertion_dict), desc="rLAV generating", unit="groups") as pbar:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["group_name", "meta_array"])
        links = None
        if mapping is not None:
            links = csv.writer(mapping, delimiter="\t", lineterminator="\n")
            links.writerow(["pre_merge_id", "rLAV_id", "status", "final_pos"])

        def emit():
            name, task = pending.popleft()
            try:
                _, metas, D, origins = task.result()
            except Exception as exc:
                raise RuntimeError(f"Failed to generate rLAVs for {name}: {exc}") from exc
            if D.ndim != 2 or D.shape[1] != len(metas):
                raise RuntimeError(f"Invalid D/metadata dimensions in {name}")
            ids = [f"{name}_rLAV{i + 1}" for i in range(len(metas))]
            if links is not None and origins is not None:
                # Emit all columns of changed groups, in pre-merge order.
                # A shifted suffix can otherwise alias an unrelated old ID.
                rows = {}
                for j, js in enumerate(origins):
                    for k in js:
                        status = "merged" if len(js) > 1 else ("unchanged" if j == k else "shifted")
                        rows[k] = (f"{name}_rLAV{k + 1}", ids[j], status, metas[j]["pos"])
                links.writerows(rows[i] for i in range(len(rows)))
            save_D_matrix(
                D,
                [f"seq{i + 1}" for i in range(D.shape[0])],
                ids,
                matrix_dir / f"{name}_D_matrix.csv",
            )
            for rid, meta in zip(ids, metas):
                meta.update(tr_metadata.get(name, {}))
                writer.writerow([rid, repr(meta)])
            pbar.update(1)

        for name in sorted(has_insertion_dict, key=lambda n: (token_order(n.split("_")[1]), int(n.split("_")[2]))):
            path = folder / f"{name}_aligned.fasta"
            info = dict(path=str(path), meta=parse_filename_metadata(path.name))
            pending.append((name, executor.submit(_components, info, has_insertion_dict, tr_groups)))
            if len(pending) >= max(1, threads * 2):
                emit()
        while pending:
            emit()
    log_tqdm_summary(pbar, logger)
