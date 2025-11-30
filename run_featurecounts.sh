#!/bin/bash
# 脚本名称: run_featurecounts.sh

# 1. 定义路径
DIR_REF="/data/xierx/rna_seq_02/00_ref"
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_COUNTS="/data/xierx/rna_seq_02/05_counts"

mkdir -p ${DIR_COUNTS}/featureCounts

# 2. 运行 featureCounts
echo "开始运行 featureCounts (包含 Multi-mapping 模式)..."

# 参数解释：
# -T 8: 8个线程
# -p: 双端测序
# -t exon -g gene_id: 统计外显子，按 gene_id 汇总
# -s 2: 链特异性 (Reverse)
# -M: 允许统计多重比对 reads
# --fraction: 多重比对 reads 进行按比例分配 (结果会有小数!)
# -C: 统计嵌合体片段 (Chimeric fragments)
# -a: 注释文件

featureCounts -T 8 \
              -p \
              -t exon \
              -g gene_id \
              -s 2 \
              -M --fraction \
              -C \
              -a ${DIR_REF}/gencode.vM38.primary_assembly.annotation.gtf \
              -o ${DIR_COUNTS}/featureCounts/all_counts.txt \
              ${DIR_ALIGN}/*.Aligned.sortedByCoord.out.bam \
              > ${DIR_COUNTS}/featureCounts/run_featurecounts.log 2>&1

echo "featureCounts 运行完成！结果保存在 05_counts/featureCounts/all_counts.txt"
