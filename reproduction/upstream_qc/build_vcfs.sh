#!/usr/bin/env bash
# Run only from a fresh, private work directory. Logs can include tool diagnostics.
# Public QC_rLAV_plot.ipynb: 4c5a54b, cells numbered from 1 incl. Markdown.
set -Eeuo pipefail
umask 077
export LC_ALL=C
: "${MODE:?expected pilot or full}" "${SRC:?expected indexed PanGenie VCF}" "${CODE:?expected absolute code directory}"
case "$MODE" in
    pilot) chromosomes=(1); small_view=(bcftools view -r chr1) ;;
    full) chromosomes=({1..22}); small_view=(bcftools view) ;;
    *) exit 64 ;;
esac
[[ "$SRC" == /* && "$CODE" == /* ]] || exit 64
for f in "$SRC" "$SRC.tbi" "$CODE/mask_small.py" "$CODE/mask_sv.py" \
         keep_samples.txt keep_samples_plink.txt CHM13_masker.bed STR_CHM13_mask_noprefix.bed; do
    [[ -s "$f" && -r "$f" ]] || { echo 'Missing required input' >&2; exit 66; }
done
for f in progress.tsv counts.tsv logs/build_vcfs.log SV_QCed.vcf 07_sindel 03_SV 05_rSV sv-prep; do
    [[ ! -L "$f" && ! -e "$f" ]] || { echo 'Output collision' >&2; exit 73; }
done
[[ ! -L logs ]] || exit 73
mkdir -p logs
mkdir 07_sindel 03_SV 05_rSV sv-prep
exec >logs/build_vcfs.log 2>&1
export TMPDIR="$PWD/sv-prep"
printf 'time\tmode\tstage\n' > progress.tsv
printf 'stage\tobserved\texpected\tstatus\n' > counts.tsv
stage() { printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$MODE" "$1" | tee -a progress.tsv; }
trap 'ec=$?; trap - ERR; stage "error_line_${LINENO}_status_$ec"; exit "$ec"' ERR
checkpoint() {
    local name=$1 n=$2 want=${3:-NA} flag=OBSERVED
    n=${n//[[:space:]]/}
    [[ "$n" =~ ^[0-9]+$ ]] || return 1
    if [[ $MODE == pilot ]]; then want=NA; fi
    if [[ $want != NA ]]; then
        if [[ $want == "$n" ]]; then flag=MATCH; else flag=DIFF; fi
    fi
    printf '%s\t%s\t%s\t%s\n' "$name" "$n" "$want" "$flag" | tee -a counts.tsv
}
check_sample_order() { bcftools query -l "$1" | cmp -s keep_samples.txt -; }
check_fam_order() { awk '{print $2}' "$1.fam" | cmp -s keep_samples.txt -; }
plink_study() { plink --threads 8 --memory 28000 "$@"; }
stage preflight
awk 'NF!=1 || seen[$1]++ {bad=1} END {if (bad || NR!=731) exit 1}' keep_samples.txt
awk 'NF!=2 || $1!=$2 {exit 1} {print $2}' keep_samples_plink.txt > 07_sindel/samples_for_bcftools.txt
cmp -s keep_samples.txt 07_sindel/samples_for_bcftools.txt
bcftools query -l "$SRC" | awk '
    NR==FNR {want[$1]=1; next}
    $1 in want {found[$1]++}
    END {for (id in want) if (found[id]!=1) exit 1}
' keep_samples.txt -
stage small_preQC
# Cell 10: assign IDs before subsetting. Stream all samples and preserve first-ALT logic.
"${small_view[@]}" "$SRC" -Ov |
    awk '
        BEGIN { OFS="\t"; i=1; prev_chr="" }
        /^##/ { print; next }
        /^#CHROM/ { print; next }
        {
            if ($1!=prev_chr) { i=1; prev_chr=$1 }
            split($5,alt_arr,","); alt=alt_arr[1]
            if (alt ~ /^<.*>$/) next
            len_diff=length($4)-length(alt)
            if (len_diff<0) len_diff=-len_diff
            if (len_diff>=50) next
            $8="."
            type=(len_diff==0) ? "SNP" : "indel"
            $3=type "_" $1 "_" i
            i++
            print
        }' |
    bcftools view -S 07_sindel/samples_for_bcftools.txt --force-samples -Ou |
    bcftools +setGT -- -t q -n . -i 'FMT/GQ<20' |
    bgzip -c > 07_sindel/sindel_731_preQC.vcf.gz
check_sample_order 07_sindel/sindel_731_preQC.vcf.gz
stage small_plink
# Historical final2 log, NOT the separate cell 11 --exclude range route.
plink_study --vcf 07_sindel/sindel_731_preQC.vcf.gz --keep-allele-order --autosome \
    --maf 0.01 --geno 0.05 --make-bed --out 07_sindel/sindel_QCed_final2
check_fam_order 07_sindel/sindel_QCed_final2
n_small=$(wc -l < 07_sindel/sindel_QCed_final2.bim)
checkpoint small_bim "$n_small" 14108912
n_indel=$(awk '$2 ~ /^indel/ {n++} END {print n+0}' 07_sindel/sindel_QCed_final2.bim)
checkpoint indel_before_mask "$n_indel" 2044152
stage small_mask
"${QC_PYTHON:-python3}" -B "$CODE/mask_small.py"
for k in SNP Indel; do
    if [[ $k == SNP ]]; then ids=valid_snps.txt; want=10846641
    else ids=valid_indels.txt; want=1839525; fi
    out="07_sindel/sindel_final_$k"
    plink_study --bfile 07_sindel/sindel_QCed_final2 --extract "07_sindel/$ids" \
        --keep-allele-order --make-bed --out "$out"
    check_fam_order "$out"
    checkpoint "${k}_after_mask" "$(wc -l < "$out.bim")" "$want"
done

# Reconstruct the upstream SV intermediate from PanGenie, independent of old BCFs.
stage sv_preparation
for i in {1..22}; do printf 'chr%d\t%d\n' "$i" "$i"; done > sv-prep/rename.tsv
for i in "${chromosomes[@]}"; do
    stage "sv_chr$i"
    bcf="sv-prep/chr$i.bcf"
    bcftools view -r "chr$i" -S keep_samples.txt -Ob -o "$bcf" "$SRC"
    check_sample_order "$bcf"
    bcftools index "$bcf"
    checkpoint "source_chr$i" "$(bcftools index -n "$bcf")"
    bcftools view -Ov "$bcf" |
        awk -v chrom="$i" '
            BEGIN { OFS="\t"; n=0 }
            /^#/ { print; next }
            {
                if (split($3,id,"-")<3) next
                if (id[3]!="INS" && id[3]!="DEL" && id[3]!="COMPLEX") next
                split($5,alt,",")
                diff=length($4)-length(alt[1])
                if (diff>-50 && diff<50) next
                $8="."
                n++
                $3="SV_chr" chrom "_" n
                print
            }' |
        bgzip -c > "sv-prep/chr$i.sv.vcf.gz"
    renamed="sv-prep/chr$i.renamed.vcf.gz"
    bcftools annotate --rename-chrs sv-prep/rename.tsv -Oz -o "$renamed" "sv-prep/chr$i.sv.vcf.gz"
    bcftools index -t "$renamed"
    checkpoint "sv_selected_chr$i" "$(bcftools index -n "$renamed")"
    printf '%s\n' "$renamed" >> sv-prep/renamed.list
done
stage sv_site_QC
bcftools concat -f sv-prep/renamed.list -Oz -o sv-prep/SV.concat.vcf.gz
bcftools view -Ou sv-prep/SV.concat.vcf.gz |
    bcftools +setGT -- -t q -n . -i 'FMT/GQ<20' |
    bcftools view -i 'MAF>=0.01 && F_MISSING<=0.2' -Oz -o sv-prep/SV_QCed.vcf.gz
bcftools index -t sv-prep/SV_QCed.vcf.gz
check_sample_order sv-prep/SV_QCed.vcf.gz
checkpoint SV_selected "$(bcftools index -n sv-prep/SV_QCed.vcf.gz)" 53498
gzip -dc sv-prep/SV_QCed.vcf.gz > SV_QCed.vcf
stage sv_plink
plink_study --vcf SV_QCed.vcf --keep-allele-order --make-bed --maf 0.01 --geno 0.2 \
    --out 03_SV/SV_QCed --autosome
check_fam_order 03_SV/SV_QCed
checkpoint SV_before_mask "$(wc -l <03_SV/SV_QCed.bim)" 53498
stage sv_mask
"${QC_PYTHON:-python3}" -B "$CODE/mask_sv.py"
plink_study --bfile 03_SV/SV_QCed --extract 03_SV/valid_SV.txt \
    --keep-allele-order --make-bed --out 03_SV/final_SV
check_fam_order 03_SV/final_SV
checkpoint SV_after_mask "$(wc -l <03_SV/final_SV.bim)" 44060
stage plink_export
# Preserve the historical command on Linux. Avoid indel/InDel collisions elsewhere.
indel_label=indel
if [[ 05_rSV -ef 05_RSV ]]; then indel_label=small_indel; fi
for type in SV "$indel_label"; do
    if [[ $type == SV ]]; then inprefix=03_SV/final_SV; else inprefix=07_sindel/sindel_final_Indel; fi
    out="05_rSV/${type}_QCed"
    plink_study --bfile "$inprefix" --keep-allele-order --recode vcf-iid --out "$out"
    bgzip -c "$out.vcf" > "$out.vcf.gz"
    bcftools index -t "$out.vcf.gz"
    check_sample_order "$out.vcf.gz"
done
stage full_LAV
[[ ! -e 05_rSV/InDel_QCed.vcf.gz && ! -e 05_rSV/InDel_QCed.vcf ]] || exit 73
bcftools concat -a "05_rSV/${indel_label}_QCed.vcf.gz" 05_rSV/SV_QCed.vcf.gz |
    bcftools sort -Oz -o 05_rSV/InDel_QCed.vcf.gz
bcftools index -t 05_rSV/InDel_QCed.vcf.gz
check_sample_order 05_rSV/InDel_QCed.vcf.gz
checkpoint InDel_QCed "$(bcftools index -n 05_rSV/InDel_QCed.vcf.gz)" 1883585
stage STR_mask
bedtools intersect -v -header -a 05_rSV/InDel_QCed.vcf.gz -b STR_CHM13_mask_noprefix.bed |
    bgzip -c > 05_rSV/LAV_STR_masked.vcf.gz
bcftools index -c 05_rSV/LAV_STR_masked.vcf.gz
check_sample_order 05_rSV/LAV_STR_masked.vcf.gz
checkpoint LAV_STR_masked "$(bcftools index -n 05_rSV/LAV_STR_masked.vcf.gz)" 724073
stage build_complete

