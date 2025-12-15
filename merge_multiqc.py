import pandas as pd
import os
import glob

# ================= 配置区域 =================
# 输入：MultiQC 生成的 data 目录路径
input_dir = "../results/multiqc_report/multiqc_data"
# 输出：最终合并的大矩阵文件名
output_file = "../results/Final_QC_Matrix.csv"
# ===========================================

def merge_qc_data():
    # 1. 找到 multiqc_data 目录下所有以 multiqc_ 开头的 txt 文件
    # 我们排除 multiqc_sources.txt，因为它不是数据表
    files = glob.glob(os.path.join(input_dir, "multiqc_*.txt"))
    files = [f for f in files if "sources" not in f and "citations" not in f]

    if not files:
        print(f"错误: 在 {input_dir} 没有找到 multiqc_*.txt 文件！")
        return

    print(f"找到 {len(files)} 个数据文件，开始合并...")

    # 2. 初始化主 DataFrame
    # 我们先读取 General Statistics 作为基础，因为它包含所有样本
    general_stats_path = os.path.join(input_dir, "multiqc_general_stats.txt")
    
    if os.path.exists(general_stats_path):
        print(f"读取基础表: {os.path.basename(general_stats_path)}")
        # MultiQC 的 txt 通常是制表符分隔，且第一列是 Sample Name
        merged_df = pd.read_csv(general_stats_path, sep="\t", index_col=0)
    else:
        print("警告: 没找到 multiqc_general_stats.txt，将尝试从第一个文件开始构建。")
        merged_df = pd.DataFrame()

    # 3. 循环读取其他文件并合并
    for file_path in files:
        filename = os.path.basename(file_path)
        
        # 跳过已经读取的 general stats
        if filename == "multiqc_general_stats.txt":
            continue

        print(f"正在合并: {filename} ...")
        try:
            # 读取当前文件
            current_df = pd.read_csv(file_path, sep="\t", index_col=0)
            
            # 有些文件名带后缀，为了防止列名冲突，给列名加个前缀（可选，MultiQC通常列名已经很清楚了）
            # 这里我们直接合并，Pandas 会自动处理重复索引
            
            # 执行合并 (按索引 Sample Name 进行 left join)
            # 使用 merge 而不是 concat 可以保证样本对齐
            if merged_df.empty:
                merged_df = current_df
            else:
                # 使用 outer join 以防某些样本在某些步骤中缺失
                merged_df = merged_df.join(current_df, rsuffix=f"_{filename.replace('multiqc_', '').replace('.txt', '')}", how='outer')
                
        except Exception as e:
            print(f"警告: 读取 {filename} 失败，跳过。原因: {e}")

    # 4. 保存结果
    print(f"合并完成！共 {merged_df.shape[0]} 个样本, {merged_df.shape[1]} 个指标。")
    merged_df.to_csv(output_file)
    print(f"结果已保存至: {output_file}")

if __name__ == "__main__":
    merge_qc_data()
