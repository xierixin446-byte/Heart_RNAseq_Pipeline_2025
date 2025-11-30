#!/bin/bash

# 1. 定义文件夹路径
DIR_RAW="/data/xierx/rna_seq_02/01_raw_data"
DIR_CLEAN="/data/xierx/rna_seq_02/03_clean_data"

# 2. 确保输出目录存在
mkdir -p ${DIR_CLEAN}

# 3. 进入生数据目录，开始批量循环
cd ${DIR_RAW}

# 这里的逻辑是：找到所有 R1 文件，然后推算出对应的 R2 文件
for file in *.R1.fq.gz
do
    # 获取样本名 (例如把 MYH6-KI-4.R1.fq.gz 变成 MYH6-KI-4)
    # 这里的 `basename` 是去掉路径，`s/` 是替换字符串
    sample_name=$(basename $file .R1.fq.gz)
    
    echo "正在处理样本: ${sample_name} ..."

    # 4. 运行 cutadapt
    # -j 4: 使用4个线程（加速）
    # -m 20: 长度小于20bp的丢掉
    # -q 20: 切除末端质量低于20的碱基
    # -a 和 -A: Illumina 通用接头序列
    cutadapt -j 4 \
    -a AGATCGGAAGAG -A AGATCGGAAGAG \
    -m 20 \
    -q 20 \
    -o ${DIR_CLEAN}/${sample_name}_clean.R1.fq.gz \
    -p ${DIR_CLEAN}/${sample_name}_clean.R2.fq.gz \
    ${sample_name}.R1.fq.gz \
    ${sample_name}.R2.fq.gz \
    > ${DIR_CLEAN}/${sample_name}_cutadapt.log 2>&1

done

echo "所有样本处理完毕！"
