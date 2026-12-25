import sys
import bisect
import os

# --- Path configuration ---
BIM_FILE = '03_SV/SV_QCed.bim'
MASK_BED = 'CHM13_masker.bed'
OUT_DIR = '03_SV'
OUT_SV = os.path.join(OUT_DIR, 'valid_SV.txt')

def normalize_chrom(chrom):
    return str(chrom).lower().replace('chr', '')

def load_mask(bed_path):
    """
    Read a BED file. This assumes the BED intervals have already been merged and do not overlap.
    """
    print(f"Loading mask file: {bed_path} ...")
    mask_data = {}
    count = 0
    with open(bed_path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            parts = line.strip().split()
            if len(parts) < 3: continue
            
            chrom = normalize_chrom(parts[0])
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError: continue
            
            if chrom not in mask_data:
                mask_data[chrom] = {'starts': [], 'ends': []}
            
            mask_data[chrom]['starts'].append(start)
            mask_data[chrom]['ends'].append(end)
            count += 1
            
    # Ensure intervals are sorted by start position.
    for chrom in mask_data:
        combined = sorted(zip(mask_data[chrom]['starts'], mask_data[chrom]['ends']))
        mask_data[chrom]['starts'] = [x[0] for x in combined]
        mask_data[chrom]['ends'] = [x[1] for x in combined]

    print(f"Loaded {count} mask intervals.")
    return mask_data

def is_overlapping(chrom, v_start, v_end, mask_data):
    """
    Check whether variant interval [v_start, v_end) overlaps masked regions.
    """
    if chrom not in mask_data:
        return False
    
    starts = mask_data[chrom]['starts']
    ends = mask_data[chrom]['ends']
    
    # Binary search: find the first masked interval with start > v_start.
    idx = bisect.bisect_right(starts, v_start)
    
    # Check the previous masked interval (index idx - 1).
    # Its start is <= v_start. If its end > v_start, it overlaps the start of the variant.
    if idx > 0:
        if ends[idx - 1] > v_start:
            return True
            
    # Check the current masked interval (index idx).
    # Its start is > v_start. If its start < v_end, the variant extends into this masked interval.
    if idx < len(starts):
        if starts[idx] < v_end:
            return True
            
    return False

def process_bim():
    print(f"Processing BIM: {BIM_FILE} with Interval Overlap Check ...")
    mask_db = load_mask(MASK_BED)
    
    stats = {
        'total': 0,
        'sv_kept': 0,
        'sv_removed': 0,
        'other_ignored': 0
    }
    
    with open(BIM_FILE, 'r') as f_in, open(OUT_SV, 'w') as f_sv:
        for line in f_in:
            parts = line.strip().split()
            if len(parts) < 6: continue
            
            stats['total'] += 1
            
            # BIM cols: 0:chr, 1:id, 2:cm, 3:pos, 4:alt, 5:ref
            chrom = normalize_chrom(parts[0])
            var_id = parts[1]
            try:
                pos_1based = int(parts[3])
            except ValueError: continue
            
            # Key step: use REF length to compute the end coordinate.
            # Note: in PLINK BIM files, column 5 is usually ALT and column 6 is REF.
            # For robustness, use the longer allele sequence to determine the span.
            a1 = parts[4]
            a2 = parts[5]
            
            # Simple rule: the reference span is determined by the REF allele.
            # When --keep-allele-order is used, column 6 (index 5) is usually REF.
            ref_seq = a2 
            
            # Handle edge cases with symbolic alleles such as <DEL>.
            # For <DEL>, the sequence length cannot be inferred directly.
            # If the BIM file was converted from a PanGenie VCF, alleles are usually explicit sequences.
            if ref_seq.startswith('<'):
                # If length cannot be determined, fall back to a point query with length set to 1.
                span = 1
            else:
                span = len(ref_seq)
            
            # Coordinate conversion.
            v_start = pos_1based - 1
            v_end = v_start + span # 0-based, left-closed, right-open
            
            # Interval-overlap check.
            masked = is_overlapping(chrom, v_start, v_end, mask_db)
            
            is_sv = var_id.startswith("SV")
            
            if masked:
                if is_sv: stats['sv_removed'] += 1
                else: stats['other_ignored'] += 1
            else:
                if is_sv:
                    f_sv.write(f"{var_id}\n")
                    stats['sv_kept'] += 1
                else:
                    stats['other_ignored'] += 1
            
            if stats['total'] % 50000 == 0:
                print(f"Processed {stats['total']} variants...", end='\r')

    print(f"\nProcessing complete.")
    print("=" * 40)
    print(f"Total Variants           : {stats['total']}")
    print(f"SV - Kept                : {stats['sv_kept']}")
    print(f"SV - Removed (Overlap)   : {stats['sv_removed']}")
    
    total_relevant = stats['sv_kept'] + stats['sv_removed']
    if total_relevant > 0:
        pct = (1-stats['sv_removed'] / total_relevant) * 100
        print(f"SV Remain Rate          : {pct:.2f}%")
    print("=" * 40)

if __name__ == "__main__":
    process_bim()