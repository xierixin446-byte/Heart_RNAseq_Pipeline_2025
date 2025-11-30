#!/bin/bash
# 脚本名称: run_rseqc_full.sh
# 功能: 运行 RSeQC 全套分析 (高精度模式)

# 1. 定义路径
DIR_ALIGN="/data/xierx/rna_seq_02/04_align"
DIR_REF="/data/xierx/rna_seq_02/00_ref"
DIR_QC="/data/xierx/rna_seq_02/06_qc/rseqc"

# 确保输出目录存在
mkdir -p ${DIR_QC}

# 引用之前生成的 BED 文件
REF_BED="${DIR_REF}/mouse_gencode.bed"

# 2. 检查 BED 文件是否存在
if [ ! -f "${REF_BED}" ]; then
    echo "错误: 未找到参考文件 ${REF_BED}"
    echo "请先运行 scripts/prep_rseqc.sh 生成 BED 文件！"
    exit 1
fi

# 3. 循环处理 BAM 文件
cd ${DIR_ALIGN}

for file in *.Aligned.sortedByCoord.out.bam
do
    sample_name=$(basename $file .Aligned.sortedByCoord.out.bam)
    echo "=================================================="
    echo "正在运行 RSeQC (全套模式): ${sample_name} ..."
    echo "=================================================="
    
    # 为每个样本创建单独的文件夹，保持整洁
    mkdir -p ${DIR_QC}/${sample_name}
    OUT_PREFIX="${DIR_QC}/${sample_name}/${sample_name}"

    # --------------------------------------------------------
    # 模块 1: Gene Body Coverage (基因主体覆盖度)
    # --------------------------------------------------------
    # 作用: 评估 RNA 降解情况 (5' vs 3' 偏差)
    # 不追求速度，我们不加任何限制参数，让它分析整个 BED 文件
    echo "[1/6] 计算基因覆盖度 (耗时较长)..."
    geneBody_coverage.py -i ${file} -r ${REF_BED} -o ${OUT_PREFIX}

    # --------------------------------------------------------
    # 模块 2: Read Distribution (Reads 分布)
    # --------------------------------------------------------
    # 作用: 统计 CDS/UTR/Intron/Intergenic 分布
    echo "[2/6] 统计 Reads 分布..."
    read_distribution.py -i ${file} -r ${REF_BED} > ${OUT_PREFIX}.read_dist.txt

    # --------------------------------------------------------
    # 模块 3: Junction Saturation (剪接位点饱和度)
    # --------------------------------------------------------
    # 作用: 评估测序深度是否足以发现新的剪接位点
    echo "[3/6] 分析剪接饱和度..."
    junction_saturation.py -i ${file} -r ${REF_BED} -o ${OUT_PREFIX}

    # --------------------------------------------------------
    # 模块 4: Infer Experiment (推断实验类型)
    # --------------------------------------------------------
    # 作用: 验证链特异性 (Strandness)。
    # 它可以反向验证你 featureCounts 的 -s 2 参数是否选对了。
    echo "[4/6] 推断链特异性..."
    infer_experiment.py -r ${REF_BED} -i ${file} > ${OUT_PREFIX}.infer_experiment.txt

    # --------------------------------------------------------
    # 模块 5: Inner Distance (插入片段内距)
    # --------------------------------------------------------
    # 作用: 验证双端测序中间片段的长度，用于辅助验证 Picard 的结果
    echo "[5/6] 计算插入片段距离..."
    inner_distance.py -i ${file} -r ${REF_BED} -o ${OUT_PREFIX}

    # --------------------------------------------------------
    # 模块 6: TIN (Transcript Integrity Number) - 高级指标
    # --------------------------------------------------------
    # 作用: 类似于 RIN 值，但它是直接从 BAM 文件计算的。
    # 它是目前衡量 RNA 完整性最专业的生信指标。
    echo "[6/6] 计算 TIN 值 (RNA 完整性评分)..."
    tin.py -i ${file} -r ${REF_BED}
    # tin.py 会自动在当前目录下生成 .tin.xls 文件，我们需要把它移到输出目录
    mv ${sample_name}.Aligned.sortedByCoord.out.tin.xls ${DIR_QC}/${sample_name}/
    mv ${sample_name}.Aligned.sortedByCoord.out.summary.txt ${DIR_QC}/${sample_name}/${sample_name}.tin_summary.txt

done

echo "RSeQC 全套分析已全部完成！"
