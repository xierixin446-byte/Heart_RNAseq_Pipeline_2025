#!/bin/bash
# 脚本名称: prep_rseqc.sh
# 作用: 将 GTF 转换为 RSeQC 需要的 BED12 格式

DIR_REF="/data/xierx/rna_seq_02/00_ref"
cd ${DIR_REF}

if [ ! -f "mouse_gencode.bed" ]; then
    echo "正在将 GTF 转换为 BED12 ..."
    
    # 1. GTF -> GenePred (利用之前的 ucsc 工具)
    gtfToGenePred gencode.vM38.primary_assembly.annotation.gtf gencode.tmp
    
    # 2. GenePred -> BED (需要先安装这个小工具，如果没有，下面会自动用 conda 装)
    # 这里的逻辑是：利用 genePredToBed 把中间文件转成 bed
    genePredToBed gencode.tmp mouse_gencode.bed
    
    rm gencode.tmp
    echo "BED 文件准备完毕: ${DIR_REF}/mouse_gencode.bed"
else
    echo "BED 文件已存在，跳过。"
fi
