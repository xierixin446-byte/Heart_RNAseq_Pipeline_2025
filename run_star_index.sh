#!/bin/bash
# 脚本名称: run_star_index.sh

# 定义路径
DIR_REF="/data/xierx/rna_seq_02/00_ref"
DIR_INDEX="/data/xierx/rna_seq_02/00_ref/star_index"

# 新建索引文件夹
mkdir -p ${DIR_INDEX}

# 运行 STAR 建索引
# --runMode genomeGenerate: 建索引模式
# --sjdbOverhang 149: 你的测序长度-1 (假设你是 PE150，这里设 149；如果是 PE100，设 99)
STAR --runThreadN 16 \
     --runMode genomeGenerate \
     --genomeDir ${DIR_INDEX} \
     --genomeFastaFiles ${DIR_REF}/GRCm39.primary_assembly.genome.fa \
     --sjdbGTFfile ${DIR_REF}/gencode.vM38.primary_assembly.annotation.gtf \
     --sjdbOverhang 149
