import pandas as pd
import os
import glob
import re

# ================= 配置区域 =================
# 输入：MultiQC 生成的 data 目录路径
input_dir = "../results/multiqc_report/multiqc_data"
# 输出：最终清洗后的矩阵文件名
output_file = "../results/Final_QC_Matrix_Cleaned.csv"

# 你的 8 个目标样本名 (必须精确匹配)
TARGET_SAMPLES = [
    "Con-1", "Con-2", "Con-3", "Con-4",
    "MYH6-KI-1", "MYH6-KI-2", "MYH6-KI-3", "MYH6-KI-4"
]
# ===========================================

def clean_and_merge():
    # 1. 初始化主矩阵，仅包含目标样本作为索引
    master_df = pd.DataFrame(index=TARGET_SAMPLES)
    master_df.index.name = "Sample"

    # 2. 找到所有 MultiQC 数据文件
    files = glob.glob(os.path.join(input_dir, "multiqc_*.txt"))
    files = [f for f in files if "sources" not in f and "citations" not in f]

    print(f"找到 {len(files)} 个 MultiQC 数据文件，开始智能合并...")

    for file_path in files:
        filename = os.path.basename(file_path)
        tool_name = filename.replace('multiqc_', '').replace('.txt', '')
        
        print(f"正在处理: {filename} ...")
        
        try:
            # 读取当前文件 (假设第一列是 Sample Name)
            current_df = pd.read_csv(file_path, sep="\t", index_col=0)
            
            # 创建一个用于存放清洗后数据的列表
            cleaned_rows = []

            # 遍历当前文件的每一行 (每一个样本/子样本)
            for raw_sample_name, row_data in current_df.iterrows():
                raw_sample_name = str(raw_sample_name)
                
                # 核心逻辑：判断这一行属于哪个目标样本
                matched_target = None
                suffix = ""

                for target in TARGET_SAMPLES:
                    # 检查 raw_sample_name 是否包含目标样本名
                    # 例如: "Con-1.R1" startswith "Con-1" -> True
                    if raw_sample_name == target or raw_sample_name.startswith(target + ".") or raw_sample_name.startswith(target + "_"):
                        matched_target = target
                        # 提取后缀 (例如 ".R1", "_FR", ".read_dist")
                        # 如果完全相等，后缀为空
                        suffix = raw_sample_name[len(target):]
                        break
                
                # 如果这一行不属于我们的 8 个样本，跳过
                if not matched_target:
                    continue

                # 处理列名：加上工具名和后缀，防止列名冲突
                # 例如: "Total Sequences" -> "fastqc_R1_Total Sequences"
                # 清洗后缀中的点和下划线，让列名更好看
                clean_suffix = suffix.replace('.', '_').replace('-', '_')
                if clean_suffix == "":
                    prefix = f"{tool_name}"
                else:
                    prefix = f"{tool_name}{clean_suffix}"
                
                new_row = row_data.add_prefix(f"{prefix}-")
                new_row.name = matched_target # 重命名索引为标准样本名
                cleaned_rows.append(new_row)

            # 如果这个文件里提取到了有用数据
            if cleaned_rows:
                # 将提取的行合并为一个临时的 DataFrame
                # axis=1 是为了处理同一个样本有多个条目 (Con-1.R1 和 Con-1.R2) 的情况
                # 我们先转为 DataFrame，如果有重复索引(Con-1出现了两次)，我们需要合并它们
                
                # 方法：先构建 DataFrame
                temp_df = pd.DataFrame(cleaned_rows)
                
                # 按索引(Sample)分组并将列合并 (比如 Con-1 有一行是 R1数据，一行是 R2数据，合并成一行)
                # combine_first 或 groupby().first() 通常可以，因为列名已经加了前缀互不相同
                temp_df = temp_df.groupby(temp_df.index).first()
                
                # 将这个工具的数据合并到主矩阵中
                master_df = master_df.join(temp_df, how='left')

        except Exception as e:
            print(f"警告: 处理 {filename} 时出错: {e}")

    # 3. 保存结果
    # 删除全为空的列 (可选)
    master_df = master_df.dropna(axis=1, how='all')
    
    print("-" * 30)
    print(f"合并完成！")
    print(f"最终矩阵包含 {master_df.shape[0]} 个样本 (行) 和 {master_df.shape[1]} 个指标 (列)。")
    print(f"行名预览: {master_df.index.tolist()}")
    
    master_df.to_csv(output_file)
    print(f"文件已保存至: {output_file}")

if __name__ == "__main__":
    clean_and_merge()
