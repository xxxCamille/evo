#!/bin/bash
# scripts/run_chirp.sh
set -euo pipefail

BASE="/home/mnt/disk1/Mingki/TERC_multiomics"
RAW_BASE="/home/mnt/disk1/Mingki/TERC_multiomics"
BOWTIE2_INDEX="/home/Mingki/ref/HiC/GneneCodeV49_hg38/bowtie2/hg38"
HG38_BLACKLIST="/home/Mingki/ref/HiC/GneneCodeV49_hg38/hg38-blacklist.v2.bed"

CHIRP_RAW="${RAW_BASE}/ChIRP_seq_TERC/CleanFq"
CHIRP_OUT="${BASE}/ChIRP"

env_base="/home/Mingki/miniforge3/envs"
BED_tools="${env_base}/BED_tools/bin"
BigWig_tools="${env_base}/BigWig_tools/bin"
SAM_BAM_tools="${env_base}/SAM_BAM_tools/bin"
mapping="${env_base}/mapping/bin"
multiqc="${env_base}/multiqc/bin"
qc="${env_base}/qc/bin"
macs3="${env_base}/macs3/bin"

mkdir -p ${CHIRP_OUT}/{bam,peaks,bigwig,qc}

declare -A CHIRP_SAMPLES=(
    ["WT_CHIRP"]="WT_CHIRP_clean"
    ["KO_CHIRP"]="KO_CHIRP_clean"
    ["WT_input"]="WT_input_clean"
    ["KO_input"]="KO_input_clean"
)

# ── 比对 + 去重 ──────────────────────────────────────────────
for SAMPLE in "${!CHIRP_SAMPLES[@]}"; do
    PREFIX="${CHIRP_SAMPLES[$SAMPLE]}"
    R1="${CHIRP_RAW}/${PREFIX}_1.fq.gz"
    R2="${CHIRP_RAW}/${PREFIX}_2.fq.gz"

    echo "=== ChIRP-seq: ${SAMPLE} ==="

    # ── Align (bowtie2) ─────────────────────────────────────
    ${mapping}/bowtie2 \
        -x ${BOWTIE2_INDEX} \
        -1 ${R1} -2 ${R2} \
        --very-sensitive \
        -p 25 \
        --rg-id "${SAMPLE}" \
        --rg "SM:${SAMPLE}" \
        --rg "PL:ILLUMINA" \
        2>${CHIRP_OUT}/qc/${SAMPLE}_align.log \
    | ${mapping}/samtools sort -@ 8 \
        -o ${CHIRP_OUT}/bam/${SAMPLE}_sorted.bam

    ${mapping}/samtools index ${CHIRP_OUT}/bam/${SAMPLE}_sorted.bam

    # ── 过滤低质量 reads ─────────────────────────────────────
    # ChIRP crosslink效率低于ChIP，使用 -q 10 而非 -q 30
    ${mapping}/samtools view -b -F 1804 -f 2 -q 10 \
        ${CHIRP_OUT}/bam/${SAMPLE}_sorted.bam \
    > ${CHIRP_OUT}/bam/${SAMPLE}_filtered.bam

    # ── 去重（picard）───────────────────────────────────────
    ${SAM_BAM_tools}/picard -Xmx8G MarkDuplicates \
        I=${CHIRP_OUT}/bam/${SAMPLE}_filtered.bam \
        O=${CHIRP_OUT}/bam/${SAMPLE}_dedup.bam \
        M=${CHIRP_OUT}/qc/${SAMPLE}_dup.txt \
        REMOVE_DUPLICATES=true \
        VALIDATION_STRINGENCY=LENIENT

    rm ${CHIRP_OUT}/bam/${SAMPLE}_filtered.bam

    ${mapping}/samtools index ${CHIRP_OUT}/bam/${SAMPLE}_dedup.bam

    # ── bigwig（加黑名单过滤）───────────────────────────────
    ${BigWig_tools}/bamCoverage \
        -b ${CHIRP_OUT}/bam/${SAMPLE}_dedup.bam \
        -o ${CHIRP_OUT}/bigwig/${SAMPLE}.bw \
        --normalizeUsing RPKM \
        --binSize 10 \
        -p 30 \
        --blackListFileName ${HG38_BLACKLIST}

    echo "  ${SAMPLE} 处理完成"
done

# ── Peak calling ─────────────────────────────────────────────
#
# 策略说明：
#   TERC 在 KO 细胞中被敲除，ChIRP 探针无法拉下 TERC 相关染色质，
#   因此 KO_CHIRP 本质上只包含非特异性结合信号。
#
#   如果仅在 peak 层面做 WT − KO 差集（原方案），由于 KO_CHIRP vs KO_input
#   几乎不会 call 到有意义的 peak，差集操作相当于无效过滤。
#
#   正确做法是在 read 层面将 KO_CHIRP 作为对照直接传入 MACS3，
#   让 MACS3 在统计模型中扣除 KO 的非特异性背景。
#
#   具体步骤：
#     Step 1: WT_CHIRP vs WT_input        → WT input-normalized peaks（去除 open chromatin 背景）
#     Step 2: WT_CHIRP vs KO_CHIRP        → TERC-specific peaks（直接利用 KO 作为阴性对照）
#     Step 3: 黑名单过滤
#     Step 4: Step 1 ∩ Step 2             → 高可信 TERC 特异性结合位点
#

echo ""
echo "=== ChIRP Peak calling ==="

# Step 1: WT_CHIRP vs WT_input（input-normalized，去除 open chromatin 背景）
echo "  --- Step 1: WT_CHIRP vs WT_input ---"
${macs3}/macs3 callpeak \
    -t ${CHIRP_OUT}/bam/WT_CHIRP_dedup.bam \
    -c ${CHIRP_OUT}/bam/WT_input_dedup.bam \
    -f BAMPE -g hs \
    -n TERC_ChIRP_WT_vs_input \
    --outdir ${CHIRP_OUT}/peaks \
    -q 0.05 \
    2>${CHIRP_OUT}/qc/TERC_ChIRP_WT_vs_input.log

# Step 2: WT_CHIRP vs KO_CHIRP（用 KO 作为阴性对照，在 read 层面扣除非特异背景）
echo "  --- Step 2: WT_CHIRP vs KO_CHIRP ---"
${macs3}/macs3 callpeak \
    -t ${CHIRP_OUT}/bam/WT_CHIRP_dedup.bam \
    -c ${CHIRP_OUT}/bam/KO_CHIRP_dedup.bam \
    -f BAMPE -g hs \
    -n TERC_ChIRP_WT_vs_KO \
    --outdir ${CHIRP_OUT}/peaks \
    -q 0.05 \
    2>${CHIRP_OUT}/qc/TERC_ChIRP_WT_vs_KO.log

# Step 3: 黑名单过滤
echo "  --- Step 3: 黑名单过滤 ---"
for PEAK in WT_vs_input WT_vs_KO; do
    ${BED_tools}/bedtools intersect \
        -a ${CHIRP_OUT}/peaks/TERC_ChIRP_${PEAK}_peaks.narrowPeak \
        -b ${HG38_BLACKLIST} \
        -v > ${CHIRP_OUT}/peaks/TERC_ChIRP_${PEAK}_filtered.bed
    echo "  ${PEAK} peaks（过滤后）: $(wc -l < ${CHIRP_OUT}/peaks/TERC_ChIRP_${PEAK}_filtered.bed)"
done

# Step 4: 取交集 → 高可信 TERC 特异性结合位点
#   同时满足两个条件：
#     (a) 相对于 input 有显著富集（排除 open chromatin 背景）
#     (b) 相对于 KO_CHIRP 有显著富集（确认是 TERC 依赖的结合）
echo "  --- Step 4: WT_vs_input ∩ WT_vs_KO → 高可信 TERC 结合位点 ---"
${BED_tools}/bedtools intersect \
    -a ${CHIRP_OUT}/peaks/TERC_ChIRP_WT_vs_input_filtered.bed \
    -b ${CHIRP_OUT}/peaks/TERC_ChIRP_WT_vs_KO_filtered.bed \
    -u > ${CHIRP_OUT}/peaks/TERC_ChIRP_highconf.bed

echo "  高可信 TERC 结合位点: $(wc -l < ${CHIRP_OUT}/peaks/TERC_ChIRP_highconf.bed)"

# ── input-subtracted bigwig（用于基因组浏览器展示）──────────
echo ""
echo "=== 生成 input-subtracted bigwig ==="

${BigWig_tools}/bamCompare \
    -b1 ${CHIRP_OUT}/bam/WT_CHIRP_dedup.bam \
    -b2 ${CHIRP_OUT}/bam/WT_input_dedup.bam \
    -o ${CHIRP_OUT}/bigwig/TERC_ChIRP_WT_vs_input.bw \
    --operation log2 \
    --binSize 10 \
    -p 16 \
    --pseudocount 1 \
    --blackListFileName ${HG38_BLACKLIST}

${BigWig_tools}/bamCompare \
    -b1 ${CHIRP_OUT}/bam/WT_CHIRP_dedup.bam \
    -b2 ${CHIRP_OUT}/bam/KO_CHIRP_dedup.bam \
    -o ${CHIRP_OUT}/bigwig/TERC_ChIRP_WT_vs_KO.bw \
    --operation log2 \
    --binSize 10 \
    -p 16 \
    --pseudocount 1 \
    --blackListFileName ${HG38_BLACKLIST}

# ── MultiQC 汇总质控报告 ─────────────────────────────────────
echo ""
echo "=== 生成 MultiQC 报告 ==="
${multiqc}/multiqc ${CHIRP_OUT}/qc/ \
    -o ${CHIRP_OUT}/qc/multiqc_report \
    --force

echo ""
echo "=== ChIRP-seq 处理完成 ==="
echo "  结果目录: ${CHIRP_OUT}"
echo "  高可信结合位点: ${CHIRP_OUT}/peaks/TERC_ChIRP_highconf.bed"
echo "  bigwig 文件: ${CHIRP_OUT}/bigwig/"
echo "  QC 报告: ${CHIRP_OUT}/qc/multiqc_report/"
