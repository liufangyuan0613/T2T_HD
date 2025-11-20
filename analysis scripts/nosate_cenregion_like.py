import sys
import pandas as pd

if len(sys.argv) != 6:
    print("Usage: python filter_multi_step.py gene_win.bed line_win.bed gc_win.bed cen_bed out_file")
    sys.exit(1)

gene_bed, line_bed, gc_bed, cen_bed, out_bed = sys.argv[1:]

# ----------- 只分析以下16条chr -----------
target_chrs = [
    'chr4','chr5','chr7','chr8','chr9','chr10','chr11','chr12','chr13',
    'chr14','chr16','chr18','chr19','chr27','chr30','chrX'
]

# 1. 读取数据
df_gene = pd.read_csv(gene_bed, sep='\t')
df_line = pd.read_csv(line_bed, sep='\t')
df_gc = pd.read_csv(gc_bed, sep='\t')
cen_df = pd.read_csv(cen_bed, sep='\t', header=None, names=['chr','start','end'])

# 2. 只留gene、LINE/L1 并且只保留目标chr
df_gene = df_gene[(df_gene['class']=='gene') & (df_gene['chr'].isin(target_chrs))]
df_line = df_line[(df_line['class']=='LINE/L1') & (df_line['chr'].isin(target_chrs))]
df_gc   = df_gc[df_gc['chr'].isin(target_chrs)]
cen_df  = cen_df[cen_df['chr'].isin(target_chrs)]

# 3. 合并候选窗口
def merge_density(df, valuecol, newcol):
    return df[['chr','start','end',valuecol]].rename(columns={valuecol:newcol})

df_merge = merge_density(df_gene, 'count', 'gene_count')
df_merge = df_merge.merge(merge_density(df_line, 'count', 'l1_count'), on=['chr','start','end'], how='inner')
df_merge = df_merge.merge(merge_density(df_gc, 'count', 'gc_content'), on=['chr','start','end'], how='inner')

# 4. 每条chr分别以centromere窗口均值±10%过滤
final_rows = []
for chrname in target_chrs:
    # 4.1 着丝粒窗口筛选
    cen_regions = cen_df[cen_df['chr']==chrname]
    in_cen = []
    for _, row in cen_regions.iterrows():
        mask = (df_merge['chr']==chrname) & (df_merge['start'] >= row['start']) & (df_merge['end'] <= row['end'])
        in_cen.append(df_merge[mask])
    cen_like = pd.concat(in_cen) if in_cen else pd.DataFrame()
    if len(cen_like)==0:
        continue
    # 4.2 计算着丝粒均值
    gene_mean = cen_like['gene_count'].mean()
    l1_mean   = cen_like['l1_count'].mean()
    gc_mean   = cen_like['gc_content'].mean()
    # 4.3 设定阈值
    def in_range(val, mean): return (val >= mean*0.9) & (val <= mean*1.1)
    # 4.4 对全chr窗口过滤
    test_rows = df_merge[df_merge['chr']==chrname].copy()
    cond1 = in_range(test_rows['gene_count'], gene_mean)
    cond2 = in_range(test_rows['l1_count'], l1_mean)
    cond3 = in_range(test_rows['gc_content'], gc_mean)
    matched = test_rows[cond1 & cond2 & cond3].copy()
    matched['gene_mean'] = gene_mean
    matched['l1_mean'] = l1_mean
    matched['gc_mean'] = gc_mean
    final_rows.append(matched)

if final_rows:
    out_df = pd.concat(final_rows)
    out_df.to_csv(out_bed, sep='\t', index=False)
    print(f"Done! {len(out_df)} candidate regions saved to {out_bed}")
else:
    print("没有找到候选区域")
