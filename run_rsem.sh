#!/bin/bash
# 脚本名称: run_rsem.sh

# 1. 定义路径
DIR_REF="/data/xierx/rna_seq_02/00_ref"
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_COUNTS="/data/xierx/rna_seq_02/05_counts"
RSEM_INDEX_DIR="${DIR_REF}/rsem_index"

mkdir -p ${DIR_COUNTS}/rsem
mkdir -p ${RSEM_INDEX_DIR}

# 2. 建立 RSEM 索引 (如果没有建过)
if [ ! -f "${RSEM_INDEX_DIR}/mouse_gencode.seq" ]; then
    echo "正在建立 RSEM 索引..."
    rsem-prepare-reference --gtf ${DIR_REF}/gencode.vM38.primary_assembly.annotation.gtf \
                           -p 8 \
                           ${DIR_REF}/GRCm39.primary_assembly.genome.fa \
                           ${RSEM_INDEX_DIR}/mouse_gencode
else
    echo "RSEM 索引已存在，跳过建立步骤。"
fi

# 3. 循环运行 RSEM 定量
cd ${DIR_ALIGN}

# 注意：这里我们寻找的是 STAR 生成的 "转录本 BAM"
for file in *.Aligned.toTranscriptome.out.bam
do
    sample_name=$(basename $file .Aligned.toTranscriptome.out.bam)
    
    echo "正在分析样本 (RSEM): ${sample_name} ..."

    # 运行 RSEM
    # --alignments: 告诉 RSEM 输入的是 BAM 文件，不是 FastQ (所以不需要 --bowtie2)
    # --paired-end: 双端测序
    # --estimate-rspd: 估计 reads 起始分布，有助于校正
    # --seed 12345: 固定随机种子，保证结果可重复 (响应你的需求)
    # --calc-ci: 如果你真的非常想算置信区间，把下面这行前面的 # 去掉，但速度会很慢！
    # --calc-ci --ci-memory 2048 \
    
    rsem-calculate-expression --paired-end \
                              --alignments \
                              --estimate-rspd \
                              --seed 12345 \
                              --forward-prob 0 \
                              --no-bam-output \
                              -p 8 \
                              ${file} \
                              ${RSEM_INDEX_DIR}/mouse_gencode \
                              ${DIR_COUNTS}/rsem/${sample_name} \
                              > ${DIR_COUNTS}/rsem/${sample_name}.rsem.log 2>&1
done

echo "RSEM 分析全部完成！"
