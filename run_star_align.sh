#!/bin/bash
# 脚本名称: run_star_align.sh

# 1. 定义路径
DIR_CLEAN="/data/xierx/rna_seq_02/03_clean_data"
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_INDEX="/data/xierx/rna_seq_02/00_ref/star_index" # 必须与上面建立的路径一致

mkdir -p ${DIR_ALIGN}
cd ${DIR_CLEAN}

# 2. 循环处理每个样本
# 这里的逻辑是寻找 _clean.R1.fq.gz 文件
for file in *_clean.R1.fq.gz
do
    # 提取样本名 (例如 MYH6-KI-4)
    # 注意：根据你上一步cutadapt的输出命名，这里要把 "_clean.R1.fq.gz" 去掉
    sample_name=$(basename $file _clean.R1.fq.gz)

    echo "正在比对样本: ${sample_name} ..."

    # 3. 运行 STAR
    STAR --runThreadN 12 \
         --genomeDir ${DIR_INDEX} \
         --readFilesIn ${sample_name}_clean.R1.fq.gz ${sample_name}_clean.R2.fq.gz \
         --readFilesCommand zcat \
         --outFileNamePrefix ${DIR_ALIGN}/${sample_name}. \
         --outSAMtype BAM SortedByCoordinate \
         --outBAMsortingThreadN 4 \
         --outSAMattributes Standard \
         --outFilterIntronMotifs RemoveNoncanonical \
         --quantMode TranscriptomeSAM GeneCounts

done

echo "所有样本比对完成！"
