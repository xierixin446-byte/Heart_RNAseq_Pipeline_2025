#!/bin/bash
# 脚本名称: run_mt_check.sh
# 功能: 计算线粒体 reads 比例并汇总

# 1. 定义路径
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_QC="/data/xierx/rna_seq_02/06_qc/mt_content"

mkdir -p ${DIR_QC}

# 准备一个汇总文件
SUMMARY_FILE="${DIR_QC}/all_samples_mt_percentage.csv"
echo "Sample,Total_Reads,Mt_Reads,Mt_Percentage" > ${SUMMARY_FILE}

# 2. 循环处理
cd ${DIR_ALIGN}

for file in *.Aligned.sortedByCoord.out.bam
do
    sample_name=$(basename $file .Aligned.sortedByCoord.out.bam)
    echo "正在分析样本: ${sample_name} ..."
    
    # --- 自动检测线粒体染色体名称 (chrM 还是 MT?) ---
    # 读取 BAM 头文件的前 100 行，查找是否有 chrM
    if samtools view -H $file | grep -q "SN:chrM"; then
        mt_chrom="chrM"
    elif samtools view -H $file | grep -q "SN:MT"; then
        mt_chrom="MT"
    else
        echo "警告: 未在头文件中找到 chrM 或 MT，跳过 ${sample_name}"
        continue
    fi

    # --- 开始计算 (使用 samtools idxstats 会比 view -c 快很多) ---
    # 如果有索引文件(.bai)，idxstats 是瞬间完成的；view -c 需要把文件读一遍，很慢
    
    # 尝试建立临时索引(如果不存在)
    if [ ! -f "${file}.bai" ]; then
        echo "  正在建立临时索引..."
        samtools index ${file}
    fi
    
    # 提取统计信息
    # idxstats 输出格式: 染色体名 序列长度 比对reads数 未比对reads数
    
    # 1. 获取线粒体 reads 数
    mt_reads=$(samtools idxstats ${file} | grep -w "${mt_chrom}" | cut -f 3)
    
    # 2. 获取总 Mapped Reads 数 (累加第3列)
    total_reads=$(samtools idxstats ${file} | awk '{s+=$3} END {print s}')
    
    # 3. 计算百分比 (使用 awk 计算，保留 4 位小数)
    percent=$(awk -v mt=$mt_reads -v tot=$total_reads 'BEGIN {printf "%.4f", (mt/tot)*100}')
    
    echo "  -> 线粒体占比: ${percent}%"
    
    # 4. 写入汇总文件
    echo "${sample_name},${total_reads},${mt_reads},${percent}" >> ${SUMMARY_FILE}

done

echo "================================================"
echo "分析完成！汇总结果已保存至: ${SUMMARY_FILE}"
echo "================================================"
# 打印一下结果给用户看
column -s, -t ${SUMMARY_FILE}
