import sys
import pandas as pd

if len(sys.argv) < 4:
    print("Usage: python filter_multi_step.py <feature1.bed> [feature2.bed] [feature3.bed] cen_bed out_file")
    sys.exit(1)

*feature_beds, cen_bed, out_bed = sys.argv[1:]

feature_dfs = []
feature_names = []
for feat in feature_beds:
    df = pd.read_csv(feat, sep='\t')
    if 'gene' in df['class'].unique():
        df = df[df['class']=='gene']
        valuecol, newcol = 'count', 'gene_count'
    elif 'LINE/L1' in df['class'].unique():
        df = df[df['class']=='LINE/L1']
        valuecol, newcol = 'count', 'l1_count'
    else:
        valuecol, newcol = 'count', 'gc_content'
    feature_dfs.append(df[['chr','start','end',valuecol]].rename(columns={valuecol:newcol}))
    feature_names.append(newcol)

df_merge = feature_dfs[0]
for next_df in feature_dfs[1:]:
    df_merge = df_merge.merge(next_df, on=['chr','start','end'], how='inner')

cen_df = pd.read_csv(cen_bed, sep='\t', header=None, names=['chr','start','end'])

final_rows = []
for chrname in cen_df['chr'].unique():
    cen_regions = cen_df[cen_df['chr']==chrname]
    in_cen = []
    for _, row in cen_regions.iterrows():
        mask = (df_merge['chr']==chrname) & (df_merge['start'] >= row['start']) & (df_merge['end'] <= row['end'])
        in_cen.append(df_merge[mask])
    cen_like = pd.concat(in_cen) if in_cen else pd.DataFrame()
    if len(cen_like)==0: continue
    means = {c: cen_like[c].mean() for c in feature_names}
    test_rows = df_merge[df_merge['chr']==chrname].copy()
    ok = pd.Series([True]*len(test_rows), index=test_rows.index)
    for col in feature_names:
        mean = means[col]
        ok &= (test_rows[col] >= mean*0.9) & (test_rows[col] <= mean*1.1)
    matched = test_rows[ok].copy()
    for col in feature_names:
        matched[f"{col}_mean"] = means[col]
    final_rows.append(matched)

if final_rows:
    out_df = pd.concat(final_rows)
    out_df.to_csv(out_bed, sep='\t', index=False)
    print(f"Done! {len(out_df)} candidate regions saved to {out_bed}")
else:
    print("There is no similar area")
