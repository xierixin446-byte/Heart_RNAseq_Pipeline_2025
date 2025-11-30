#!/bin/bash
# 脚本名称: run_picard_full.sh
# 功能: 运行完整的 6 项 Picard 分析

# 1. 定义路径
DIR_REF="/data/xierx/rna_seq_02/00_ref"
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_QC="/data/xierx/rna_seq_02/06_qc/picard"

mkdir -p ${DIR_QC}

# 定义参考文件路径
REF_FASTA="${DIR_REF}/GRCm39.primary_assembly.genome.fa"
REF_FLAT="${DIR_REF}/refFlat.txt"

# 2. 循环处理 BAM 文件
cd ${DIR_ALIGN}

for file in *.Aligned.sortedByCoord.out.bam
do
    sample_name=$(basename $file .Aligned.sortedByCoord.out.bam)
    echo "========================================"
    echo "正在运行 Picard QC: ${sample_name} ..."
    echo "========================================"
    
    # 创建该样本的输出目录
    mkdir -p ${DIR_QC}/${sample_name}
    OUT_DIR="${DIR_QC}/${sample_name}"

    # ---------------------------------------------------------
    # 任务 1: CollectMultipleMetrics (综合指标)
    # 这会生成以 sample_name.multiple_metrics 为前缀的一系列文件
    # ---------------------------------------------------------
    picard CollectMultipleMetrics \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.multiple_metrics \
        R=${REF_FASTA} \
        ASSUME_SORTED=true

    # ---------------------------------------------------------
    # 任务 2: MarkDuplicates (标记重复)
    # ---------------------------------------------------------
    picard MarkDuplicates \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.markdup.bam \
        M=${OUT_DIR}/${sample_name}.markdup_metrics.txt \
        ASSUME_SORTED=true \
        REMOVE_DUPLICATES=false

    # ---------------------------------------------------------
    # 任务 3: CollectRnaSeqMetrics (RNA 特有指标)
    # ---------------------------------------------------------
    picard CollectRnaSeqMetrics \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.rna_metrics.txt \
        REF_FLAT=${REF_FLAT} \
        STRAND=SECOND_READ_TRANSCRIPTION_STRAND \
        RIBOSOMAL_INTERVALS=null

    # ---------------------------------------------------------
    # 任务 4: CollectInsertSizeMetrics (插入片段长度)
    # ---------------------------------------------------------
    picard CollectInsertSizeMetrics \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.insert_size_metrics.txt \
        H=${OUT_DIR}/${sample_name}.insert_size_histogram.pdf

    # ---------------------------------------------------------
    # 任务 5: CollectAlignmentSummaryMetrics (比对摘要)
    # ---------------------------------------------------------
    picard CollectAlignmentSummaryMetrics \
        R=${REF_FASTA} \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.alignment_summary.txt

    # ---------------------------------------------------------
    # 任务 6: CollectGcBiasMetrics (GC 偏差)
    # ---------------------------------------------------------
    picard CollectGcBiasMetrics \
        I=${file} \
        O=${OUT_DIR}/${sample_name}.gc_bias_metrics.txt \
        CHART=${OUT_DIR}/${sample_name}.gc_bias_metrics.pdf \
        S=${OUT_DIR}/${sample_name}.gc_bias_summary.txt \
        R=${REF_FASTA}

done

echo "所有 Picard 任务 (6项) 全部完成！"
