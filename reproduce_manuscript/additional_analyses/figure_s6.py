"""Recover source rows for the four Hallmark panels. Input is the enrichment result."""
from pathlib import Path
import sys,math,hashlib,csv
import pandas as pd
if not __debug__: raise SystemExit("Run without -O")
root=Path(__file__).resolve().parents[1]
dest=Path(sys.argv[1])
panels=['GSE162876_FPC_Mild_vs_Control','GSE162876_FPC_Advanced_vs_Control','GSE126848_NASH_vs_Normal','GSE59717_HSV1_vs_MOCK']
rows=[]
def genes(s):
    return set(str(s).split(';'))-{''}
for key,name in zip('ABCD',panels):
    base=root/('applications/GSE162876_FPC/outputs' if key in 'AB' else 'additional_analyses/hallmark')/name
    info=pd.read_csv(base/'run_metadata.csv').iloc[0]
    assert info.dataset==name
    ranked=pd.read_csv(base/'gene_ranked_list.rnk',sep='\t',header=None,keep_default_na=False)
    assert len(ranked)==info.retained_ranked_genes and ranked[0].is_unique
    assert ranked[1].is_monotonic_decreasing
    sets=pd.read_csv(base/'candidate_gene_sets.tsv',sep='\t',keep_default_na=False)
    cs=sets.loc[sets.candidate_set=='dsRNASeeker_all_candidate_genes','genes']
    assert len(cs)==1
    selected=genes(cs.iloc[0])
    assert selected<=set(ranked[0]) and len(selected)==info.candidate_genes_in_ranked_universe
    df=pd.read_csv(base/'hallmark_fgsea_all.csv',keep_default_na=False)
    assert df.pathway.is_unique and set(df.dataset)=={name}
    assert set(df.case)=={info['case']} and set(df.control)=={info.control}
    for rec in df.itertuples():
        overlap=selected & genes(rec.leadingEdge)
        assert overlap==genes(rec.candidate_leading_edge) and len(overlap)==rec.candidate_leading_edge_n,(key,rec.pathway)
    df['padj']=pd.to_numeric(df.padj,errors='coerce')
    df=df.loc[df.padj.map(math.isfinite)].copy()
    df['strength']=df.NES.abs()
    top=df.sort_values(['padj','strength'],ascending=[True,False]).head(15)
    assert len(top)==15
    for j,rec in enumerate(top.itertuples(),1):
        rows.append([key,j,name,rec.pathway,format(rec.NES,'.10g'),format(rec.padj,'.10g'),rec.candidate_leading_edge_n])
    print('S6'+key,name,'ranked',len(ranked),'candidate genes',len(selected),'paths displayed',len(top))
out=dest/'FigureS6_plot_data.tsv'
with out.open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['panel','order','dataset','pathway','NES','FDR','candidate_leading_edge_n'])
    w.writerows(rows)
ref=root/'additional_analyses/hallmark/FigureS6_plot_data.tsv'
assert ref.read_bytes()==out.read_bytes(), 'Panel source data differ'
print('PASS S6 A-D panel data, order and leading-edge intersections. No new enrichment fit.')
# Check the locations of the colored points against the axes in the supplied composite.
# The pixel calibration is specific to this exported image and is independent of the table order check.
import numpy as np
from PIL import Image
rgb=np.array(Image.open(root/'figures/FigureS6_FINAL.png').convert('RGB'))
assert rgb.shape==(1400,2100,3)
errors=[]
for i,(zero,step) in enumerate([(569.3,146.05),(624.3,124.71),(561.2,147.24),(690.9,116.79)]):
    frame=rgb[(i//2)*700:(i//2+1)*700,(i%2)*1050:(i%2+1)*1050]
    color=np.ptp(frame,axis=2)>20
    for j,values in enumerate(rows[i*15:i*15+15]):
        x=np.where(color[60+j*40:94+j*40,260:918])[1]+260
        assert len(x)
        errors.append(abs((int(x.min())+int(x.max()))/2-(zero+step*float(values[4]))))
assert max(errors)<2,'Check the S6 artwork against the table and panel layout'
print('PASS S6 colored point positions within 2 pixels on the supplied axes. Maximum residual',round(max(errors),3))
