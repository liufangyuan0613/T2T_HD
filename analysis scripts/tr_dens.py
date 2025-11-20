import pandas as pd
import sys

# 检查命令行参数
if len(sys.argv) != 4:
    print("Usage: python calculate_tr_density.py <trf_input_file> <genome_lengths_file> <output_file>")
    sys.exit(1)

# 获取命令行传递的文件路径和参数
trf_input_file = sys.argv[1]
genome_lengths_file = sys.argv[2]
output_file = sys.argv[3]

# 读取 TRF 输出文件，假设文件格式使用制表符或空格分隔
df = pd.read_csv(trf_input_file, sep="\t", header=0)

# 计算每个重复序列的长度
df['repeat_length'] = df['End Position'] - df['Start Position'] + 1

# 读取基因组的长度信息，这样可以根据每个染色体的长度做滑动窗口
genome_lengths = pd.read_csv(genome_lengths_file, sep="\t", header=None, names=["chromosome", "length"])

# 计算 1Mb 窗口中的 TR Density
window_size = 100000  # 1Mb = 1,000,000 bp
tr_density_results = []

# 遍历基因组中的每个染色体
for index, row in genome_lengths.iterrows():
    chromosome = row["chromosome"]
    chrom_length = int(row["length"])  # 将 chrom_length 转换为整数
    
    # 提取该染色体上的 TRF 区域
    chrom_trf = df[df['Sequence ID'] == chromosome]
    
    # 创建一个列表用于存储该染色体上的窗口 TR density
    for start_pos in range(0, chrom_length, window_size):
        end_pos = min(start_pos + window_size, chrom_length)
        
        # 计算当前窗口内的重复序列长度
        repeats_in_window = chrom_trf[(chrom_trf['Start Position'] < end_pos) & (chrom_trf['End Position'] > start_pos)]
        
        # 考虑拷贝数，重复序列的总长度 = repeat_length * copy_number
        total_repeat_in_window = (repeats_in_window['repeat_length'] * repeats_in_window['Copy Number']).sum()
        
        # 计算窗口内的 TR density
        tr_density = total_repeat_in_window / window_size  # 密度 = 重复长度 / 窗口大小
        tr_density_results.append([chromosome, start_pos, end_pos, tr_density])

# 将结果转化为 DataFrame 并保存
tr_density_df = pd.DataFrame(tr_density_results, columns=["chromosome", "start", "end", "tr_density"])

# 输出结果到制表符分隔的文件
tr_density_df.to_csv(output_file, sep='\t', index=False)

print(f"TR Density calculation complete. Results saved to {output_file}.")

