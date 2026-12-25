import os
import pysam
import time
from pathlib import Path
from ..utils.logging_utils import get_logger

logger = get_logger(__name__)

def run_qc(vcf_path: str, 
           out_dir: str, 
           prefix: str, 
           tr_div_threshold: float = None, 
           exclude_type: str = None, 
           extract_type: str = None, 
           min_rl: int = None, 
           max_rl: int = None):
    """
    Filter rSV VCF based on TR metrics (TR_DIV, TR_TYPE, RL).
    Supports 'TR' as a wildcard for both STR and VNTR.
    """
    
    # 1. 准备输入输出
    if not os.path.exists(vcf_path):
        raise FileNotFoundError(f"Input VCF not found: {vcf_path}")
    
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    out_name = f"{prefix}.QC.vcf"
    out_path = os.path.join(out_dir, out_name)
    
    # 使用 pysam 自动处理 gzip
    vcf_in = pysam.VariantFile(vcf_path, "r")
    
    # 更新 Header
    cmd_record = f'##SVrefiner_QC_Command="TR_DIV={tr_div_threshold}, Exclude={exclude_type}, Extract={extract_type}, RL={min_rl}-{max_rl}"'
    vcf_in.header.add_line(cmd_record)
    
    vcf_out = pysam.VariantFile(out_path, "w", header=vcf_in.header)
    
    # 2. 统计计数器 (改名 Failed -> Filtered)
    stats = {
        "Total": 0,
        "Passed": 0,
        "Filtered_TR_DIV": 0,
        "Filtered_Exclude": 0,
        "Filtered_Extract": 0,
        "Filtered_MinRL": 0,
        "Filtered_MaxRL": 0
    }
    
    logger.info(f"Starting QC on {vcf_path}...")
    start_time = time.time()

    # 3. 遍历过滤
    for record in vcf_in:
        stats["Total"] += 1
        
        # --- Filter 1: TR_DIV (Divergence Score) ---
        if tr_div_threshold is not None:
            div = record.info.get("TR_DIV")
            if div is not None and div >= tr_div_threshold:
                stats["Filtered_TR_DIV"] += 1
                continue

        # --- Filter 2 & 3: TR_TYPE (STR / VNTR / TR) ---
        tr_type = record.info.get("TR_TYPE") 
        
        # Exclude Logic
        if exclude_type is not None:
            should_exclude = False
            if exclude_type == 'TR':
                if tr_type is not None: should_exclude = True
            elif tr_type == exclude_type:
                should_exclude = True
            
            if should_exclude:
                stats["Filtered_Exclude"] += 1
                continue
        
        # Extract Logic
        if extract_type is not None:
            should_keep = False
            if extract_type == 'TR':
                if tr_type is not None: should_keep = True
            elif tr_type == extract_type:
                should_keep = True
            
            if not should_keep:
                stats["Filtered_Extract"] += 1
                continue

        # --- Filter 4: RL (Repeat Length) ---
        if min_rl is not None or max_rl is not None:
            rl = record.info.get("RL")
            if rl is not None:
                if min_rl is not None and rl < min_rl:
                    stats["Filtered_MinRL"] += 1
                    continue
                if max_rl is not None and rl > max_rl:
                    stats["Filtered_MaxRL"] += 1
                    continue
            else:
                pass

        # --- Passed ---
        vcf_out.write(record)
        stats["Passed"] += 1

    vcf_in.close()
    vcf_out.close()
    
    # 4. 输出统计报告 (带百分比)
    total = stats['Total']
    
    def _pct(count):
        if total == 0: return "0.00%"
        return f"{count/total*100:.2f}%"

    logger.info(f"QC Completed. Output: {out_path}")
    logger.info("-" * 50)
    logger.info(f"{'Metric':<25} {'Count':<10} {'Percentage':<10}")
    logger.info("-" * 50)
    logger.info(f"{'Total Variants':<25} {total:<10} {'100.00%':<10}")
    logger.info(f"{'Passed QC':<25} {stats['Passed']:<10} {_pct(stats['Passed']):<10}")
    logger.info("-" * 50)
    
    if tr_div_threshold: 
        logger.info(f"{'Filtered (High TR_DIV)':<25} {stats['Filtered_TR_DIV']:<10} {_pct(stats['Filtered_TR_DIV']):<10}")
    if exclude_type:     
        logger.info(f"{'Filtered (Exclude)':<25} {stats['Filtered_Exclude']:<10} {_pct(stats['Filtered_Exclude']):<10}")
    if extract_type:     
        logger.info(f"{'Filtered (Extract)':<25} {stats['Filtered_Extract']:<10} {_pct(stats['Filtered_Extract']):<10}")
    if min_rl:           
        logger.info(f"{'Filtered (Short RL)':<25} {stats['Filtered_MinRL']:<10} {_pct(stats['Filtered_MinRL']):<10}")
    if max_rl:           
        logger.info(f"{'Filtered (Long RL)':<25} {stats['Filtered_MaxRL']:<10} {_pct(stats['Filtered_MaxRL']):<10}")
    logger.info("-" * 50)

    return out_path