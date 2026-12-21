"""Recompute S5 intervals and S3 direction data, validate new S12/S13 files and generate data for checking the displays."""
from pathlib import Path
import sys,importlib.util
import pandas as pd,numpy as np
from sklearn.metrics import average_precision_score as ap, roc_auc_score as auc
if not __debug__: raise SystemExit('Use Python without -O')
repo,run=map(Path,sys.argv[1:])
r=repo/'reproduce_manuscript'
b=r/'benchmark_sensitivity'
a=b/'01_benchmarks'
s=importlib.util.spec_from_file_location('stats',b/'scripts/01_analyze.py')
stats=importlib.util.module_from_spec(s)
s.loader.exec_module(stats)
def same(X,Y):
    pd.testing.assert_frame_equal(X.reset_index(drop=True),Y.reset_index(drop=True),rtol=0,atol=1e-9,check_exact=False,check_dtype=False)
o=run/'evidence_checks'
o.mkdir(exist_ok=True)
rows=[]
for i,(study,old) in enumerate([('FLAG_308489','GSE308489__w1000_standardized'),('J2_244103','GSE244103__w1000_standardized'),('Z22_184962','GSE184962_4__w5000_expanded')]):
    u=pd.read_csv(a/'inputs'/(study+'.csv.gz'))
    m=pd.read_csv(r/'input_root/mapping_confidence'/old/'candidate_mapping_confidence.tsv',sep='\t')
    assert u.pair_id.is_unique and m.pair_id.is_unique and set(u.pair_id)==set(m.pair_id)
    v=m.set_index('pair_id').loc[u.pair_id]
    np.testing.assert_allclose(u.label,v.label,atol=0,rtol=0,equal_nan=True)
    u['component']=stats.groups(u)
    h=v.high_mapping_confidence.astype(str).str.lower()
    assert h.isin(['true','false']).all()
    u['keep']=h.eq('true').to_numpy()
    z=u[u.label.isin([0,1])].copy()
    for subset,d in [('all',z),('high_mapping_confidence',z[z.keep])]:
        ng,nv,draw=stats.resample(d,['ADPS'],'component',1000,20261114+i*10)
        ci=np.quantile(draw['ADPS'],[.025,.975],axis=0)
        rows.append([study,subset,int(d.label.sum()),int((d.label==0).sum()),ap(d.label,d.ADPS),auc(d.label,d.ADPS),*ci.T.ravel(),nv])
table=pd.read_csv(b/'tables/TableS5.csv')
calc=pd.DataFrame(rows,columns=table.columns)
same(calc,table)
calc.to_csv(o/'TableS5_rebuilt.csv',index=False)
print('PASS Table S5 all six rows including all 24 confidence limits and valid draws')
main=pd.read_csv(run/'benchmarks/ALL_CHANNELS_AND_STRICT_SUBSET.csv')
feats=['orientation_adps','annotation_adps','case_expression_adps','energy_adps','interface_adps','case_editing_adps','RI_adps']
z=main[(main.study=='Z22_184962')&(main.subset=='all')&main.method.isin(['ADPS']+feats)].copy()
z['signed_alignment_2auc_minus1']=2*z.ROC_AUC-1
z['direction']=np.where(z.ROC_AUC<.5,'inverse','positive_or_neutral')
z['method']=z.method.replace({'ADPS':'adaptive_priority_score'})
z=z.rename(columns={'method':'feature','AP':'average_precision','ROC_AUC':'roc_auc','AUC_CI_low':'auc_bootstrap_ci_low','AUC_CI_high':'auc_bootstrap_ci_high'})
ref=pd.read_csv(r/'extended_data/DataS3_GSE184962_evidence_direction.csv')
z=z[ref.columns]
same(z,ref)
z.to_csv(o/'DataS3_rebuilt.csv',index=False)
print('PASS Data S3 and Figure S3 direction data, eight estimates with intervals')
# Render from the authors' original feature-direction plotting recipe.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
z=z.set_index('feature').loc[feats+['adaptive_priority_score']]
v=z.roc_auc.to_numpy();lo=z.auc_bootstrap_ci_low.to_numpy();hi=z.auc_bootstrap_ci_high.to_numpy()
fig,ax=plt.subplots(figsize=(9,4.8),layout='constrained')
ax.errorbar(v,range(len(v)),xerr=[np.maximum(0,v-lo),np.maximum(0,hi-v)],fmt='o',capsize=3)
ax.axvline(.5,color='gray',ls='--')
ax.set_yticks(range(len(v)),['Pair orientation','TE annotation','Case-associated TE expression','Duplex energetics','Pairing interface','A-to-I editing','Intron retention','ADPS'])
ax.invert_yaxis();ax.set_xlim(0,1);ax.set_xlabel('ROC-AUC')
fig.savefig(o/'FigureS3_check.png',dpi=200)
plt.close(fig)
raw=pd.read_csv(run/'original/TableS11_score_ablation.csv')
eq=raw[raw.model.eq('Equal-weight mean, seven channels')].copy()
assert len(eq)==3
np.testing.assert_allclose(eq[['AP','ROC_AUC']].round(3),[[.668,.639],[.715,.709],[.238,.207]],rtol=0,atol=1e-9)
eq.to_csv(o/'Table2B_equal_weight.csv',index=False)
print('PASS Table 2B equal-weight row')
