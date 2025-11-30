#!/bin/bash
# 脚本名称: prep_picard.sh
# 作用: 为 Picard 准备 .dict 和 refFlat 文件

DIR_REF="/data/xierx/rna_seq_02/00_ref"

cd ${DIR_REF}

# 1. 创建 .dict 字典文件 (Picard 必须要有这个才能工作)
# 输入: .fa, 输出: .dict
if [ ! -f "GRCm39.primary_assembly.genome.dict" ]; then
    echo "正在生成 sequence dictionary ..."
    picard CreateSequenceDictionary \
        R=GRCm39.primary_assembly.genome.fa \
        O=GRCm39.primary_assembly.genome.dict
fi

# 2. 将 GTF 转换为 refFlat (CollectRnaSeqMetrics 需要)
# 注意：我们先解压 GTF 才能转换，转换后再压缩回去
if [ ! -f "refFlat.txt" ]; then
    echo "正在生成 refFlat.txt ..."
    
    # 使用 ucsc 工具转换
    # -genePredExt -geneNameAsName2 是标准参数，保证格式正确
    gtfToGenePred -genePredExt -geneNameAsName2 \
        gencode.vM38.primary_assembly.annotation.gtf \
        refFlat.tmp
    
    # 调整格式以适配 Picard (增加表头或列调整)
    # 这一步是标准的 hack 操作，把前10列提取出来作为标准的 refFlat
    paste <(cut -f 12 refFlat.tmp) <(cut -f 1-10 refFlat.tmp) > refFlat.txt
    
    rm refFlat.tmp
    echo "refFlat.txt 生成完毕"
fi

echo "Picard 参考文件准备完成！"
