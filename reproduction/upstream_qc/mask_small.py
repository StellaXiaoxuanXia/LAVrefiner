import sys
import bisect
import os

# --- Path configuration ---
BIM_FILE = '07_sindel/sindel_QCed_final2.bim'
MASK_BED = 'CHM13_masker.bed'
OUT_DIR = '07_sindel'
OUT_SNP = os.path.join(OUT_DIR, 'valid_snps.txt')     # IDs of retained SNPs.
OUT_INDEL = os.path.join(OUT_DIR, 'valid_indels.txt') # IDs of retained indels.

def normalize_chrom(chrom):
    """Standardize chromosome names."""
    return str(chrom).lower().replace('chr', '')

def load_mask(bed_path):
    """Read BED intervals and build an interval table."""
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
    """Check whether variant interval [v_start, v_end) overlaps masked regions."""
    if chrom not in mask_data: return False
    starts = mask_data[chrom]['starts']
    ends = mask_data[chrom]['ends']
    
    idx = bisect.bisect_right(starts, v_start)
    
    # Check the previous interval.
    if idx > 0:
        if ends[idx - 1] > v_start: return True
    # Check the current interval.
    if idx < len(starts):
        if starts[idx] < v_end: return True
            
    return False

def process_bim():
    print(f"Processing BIM: {BIM_FILE} with Interval Overlap Check ...")
    mask_db = load_mask(MASK_BED)
    
    stats = {
        'total': 0,
        'snp_kept': 0, 'snp_removed': 0,
        'indel_kept': 0, 'indel_removed': 0,
        'other_ignored': 0 
    }
    
    with open(BIM_FILE, 'r') as f_in, \
         open(OUT_SNP, 'w') as f_snp, \
         open(OUT_INDEL, 'w') as f_indel:
        
        for line in f_in:
            parts = line.strip().split()
            if len(parts) < 6: continue
            
            stats['total'] += 1
            
            chrom = normalize_chrom(parts[0])
            var_id = parts[1]
            try:
                pos_1based = int(parts[3])
            except ValueError: continue
            
            # Compute the end coordinate.
            ref_seq = parts[5] 
            if ref_seq.startswith('<'): span = 1
            else: span = len(ref_seq)
            
            v_start = pos_1based - 1
            v_end = v_start + span
            
            masked = is_overlapping(chrom, v_start, v_end, mask_db)
            
            is_snp = var_id.startswith("SNP")
            is_indel = var_id.startswith("indel")
            
            if masked:
                if is_snp: stats['snp_removed'] += 1
                elif is_indel: stats['indel_removed'] += 1
                else: stats['other_ignored'] += 1
            else:
                if is_snp:
                    f_snp.write(f"{var_id}\n")
                    stats['snp_kept'] += 1
                elif is_indel:
                    f_indel.write(f"{var_id}\n")
                    stats['indel_kept'] += 1
                else:
                    stats['other_ignored'] += 1
            
            if stats['total'] % 200000 == 0:
                print(f"Processed {stats['total']} variants...", end='\r')

    # --- Summary statistics ---
    total_snp = stats['snp_kept'] + stats['snp_removed']
    total_indel = stats['indel_kept'] + stats['indel_removed']
    
    # Avoid division by zero.
    snp_kept_pct = (stats['snp_kept'] / total_snp * 100) if total_snp > 0 else 0
    snp_rem_pct = (stats['snp_removed'] / total_snp * 100) if total_snp > 0 else 0
    
    indel_kept_pct = (stats['indel_kept'] / total_indel * 100) if total_indel > 0 else 0
    indel_rem_pct = (stats['indel_removed'] / total_indel * 100) if total_indel > 0 else 0

    print(f"\nProcessing complete.")
    print("=" * 60)
    print(f"Total Variants Processed : {stats['total']}")
    print("-" * 60)
    
    # SNP summary.
    print(f"SNP Total                : {total_snp}")
    print(f"  - Kept                 : {stats['snp_kept']:<10} ({snp_kept_pct:.2f}%) -> Saved to {OUT_SNP}")
    print(f"  - Removed (Masked)     : {stats['snp_removed']:<10} ({snp_rem_pct:.2f}%)")
    print("-" * 60)
    
    # Indel summary.
    print(f"Indel Total              : {total_indel}")
    print(f"  - Kept                 : {stats['indel_kept']:<10} ({indel_kept_pct:.2f}%) -> Saved to {OUT_INDEL}")
    print(f"  - Removed (Masked)     : {stats['indel_removed']:<10} ({indel_rem_pct:.2f}%)")
    print("-" * 60)
    
    # Overall summary.
    total_removed = stats['snp_removed'] + stats['indel_removed']
    rem_pct = (total_removed / stats['total'] * 100) if stats['total'] > 0 else 0
    print(f"Overall Removed          : {total_removed} ({rem_pct:.2f}%)")
    print("=" * 60)

if __name__ == "__main__":
    process_bim()