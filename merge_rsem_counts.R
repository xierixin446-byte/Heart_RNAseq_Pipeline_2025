# 脚本名称: merge_rsem_counts.R
# 功能: 合并 RSEM 输出的 Counts, TPM, FPKM 矩阵

# 1. 设置工作目录 (你的 RSEM 结果所在目录)
# 根据你之前的运行，结果应该在 05_counts/rsem/ 下
target_dir <- "/data/xierx/rna_seq_02/05_counts/rsem"
setwd(target_dir)

# 2. 找到所有基因层面的结果文件
# pattern 匹配你之前生成的 .genes.results
files <- list.files(path = target_dir, pattern = "\\.genes\\.results$", full.names = TRUE, recursive = TRUE)

if(length(files) == 0) {
  stop("错误: 未找到 .genes.results 文件，请检查路径或 RSEM 是否运行成功！")
}

print(paste("共找到", length(files), "个样本文件"))

# 3. 初始化矩阵
# 读取第一个文件作为模板
print(paste("正在读取第 1 个样本:", basename(files[1])))
data_template <- read.table(files[1], header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 提取基因 ID (去重版本号，保留前15位，例如 ENSMUSG00000000001)
# 注意：如果不需要去版本号，可以把 substr 去掉
gene_ids <- data_template$gene_id
# gene_ids_clean <- substr(gene_ids, 1, 18) # 小鼠 Ensembl ID 长度通常为 18 (ENSMUSG...)
# 这里我们暂时保留原名，最后再处理，防止 ID 重复报错

# 初始化三个空数据框
counts_matrix <- data.frame(row.names = gene_ids)
tpm_matrix    <- data.frame(row.names = gene_ids)
fpkm_matrix   <- data.frame(row.names = gene_ids)

# 4. 循环读取并合并
for (f in files) {
  # 获取样本名 (从文件名中提取，例如 Con-1.genes.results -> Con-1)
  sample_name <- basename(f)
  sample_name <- sub(".genes.results", "", sample_name)
  
  print(paste("正在处理:", sample_name))
  
  # 读取数据
  tmp_data <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  
  # 确保行顺序一致 (非常重要！)
  # 使用 match 函数对齐行
  idx <- match(rownames(counts_matrix), tmp_data$gene_id)
  tmp_data <- tmp_data[idx, ]
  
  # 填充数据到矩阵
  counts_matrix[, sample_name] <- tmp_data$expected_count
  tpm_matrix[, sample_name]    <- tmp_data$TPM
  fpkm_matrix[, sample_name]   <- tmp_data$FPKM
}

# 5. 导出结果 (保存为 CSV，Excel 可直接打开)
output_path <- "/data/xierx/rna_seq_02/05_counts/"

print("正在保存 Count 矩阵...")
write.csv(counts_matrix, file = paste0(output_path, "RSEM_all_counts.csv"))

print("正在保存 TPM 矩阵...")
write.csv(tpm_matrix, file = paste0(output_path, "RSEM_all_TPM.csv"))

print("正在保存 FPKM 矩阵...")
write.csv(fpkm_matrix, file = paste0(output_path, "RSEM_all_FPKM.csv"))

print("任务完成！所有矩阵已保存在 05_counts 目录下。")
