#!/usr/bin/env python3
"""Verify frozen manuscript metrics and replay processed ADPS and grouped L2 fits.
No raw sequencing jobs or writes to frozen inputs. Optional transfer replay comparison.
"""
from pathlib import Path
import argparse,hashlib,json,sys,subprocess,warnings
import numpy as np,pandas as pd
from sklearn.metrics import average_precision_score as AP,roc_auc_score as AUC
p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--transfer-replay',type=Path);a=p.parse_args();repo=a.repo.resolve();b=repo/'reproduce_manuscript/benchmark_sensitivity';r=b/'02_radius';n=b/'01_benchmarks';t=b/'03_transfer';tab=b/'tables';sys.path.insert(0,str(repo));from modules import priority as pr,supervised as sup
warnings.filterwarnings('ignore',category=FutureWarning)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def eq(x,y,tol=1e-10):assert np.allclose(x,y,rtol=0,atol=tol,equal_nan=True),(x,y)
def met(y,z):return [AP(y,z),AUC(y,z)]
prov=json.loads((b/'DECEMBER_2026_PROVENANCE.json').read_text())
for f,h in prov['model_modules'].items():assert sha(repo/'modules'/f)==h,f
for line in (b/'SHA256SUMS.txt').read_text().splitlines():
 h,f=line.split('  ',1);assert sha(b/f)==h,f
# principal, individual-channel and held-out panel results
feats=pr.ADPS_FEATURES;tbl=pd.read_csv(tab/'Table2A.csv');s4=pd.read_csv(tab/'TableS4.csv');o=pd.read_csv(n/'OOF_predictions_comparison.csv.gz');fold=pd.read_csv(n/'fold_metrics_comparison.csv');allm=pd.read_csv(n/'ALL_CHANNELS_AND_STRICT_SUBSET.csv')
for s in ['FLAG_308489','J2_244103','Z22_184962']:
 d=pd.read_csv(n/'inputs'/f'{s}.csv.gz').set_index('pair_id');assert d.index.is_unique;d=d[d.label.isin([0,1])];z=pd.read_csv(n/f'{s}_verified_labeled_scores.csv').set_index('pair_id');assert set(d.index)==set(z.index);z=z.loc[d.index];eq(z.label,d.label)
 for method in ['ADPS','Supervised']:
  v=tbl[(tbl.study==s)&(tbl.method==method)&(tbl.subset=='all')].iloc[0];eq(met(d.label,d[method]),[v.AP,v.ROC_AUC]);eq(d[method],z[method]);assert (len(d),int(d.label.sum()),int((d.label==0).sum()))==(v.n,v.positive,v.negative)
 for q in allm[(allm.study==s)&(allm.subset=='all')].itertuples(index=False):
  if q.method in z.columns:eq(met(z.label,z[q.method]),[q.AP,q.ROC_AUC])
 for panel,k in [('Core-3',3),('Structure-5',5),('Full-7',7)]:
  v=o[(o.study==s)&(o.configuration=='review')&(o.panel==panel)].copy();assert v.pair_id.is_unique and set(v.pair_id)==set(d.index);x=d.loc[v.pair_id].reset_index();y=x.label.astype(int);eq(y,v.label);assert v.groupby('group_id').fold.nunique().max()==1;f=v.fold.to_numpy();pred=np.zeros(len(x));q=s4[(s4.study==s)&(s4.panel==panel)].iloc[0];eq(met(y,v.prediction),[q.AP,q.ROC_AUC]);fm=[]
  for kfold in range(1,6):
   tr=f!=kfold;te=~tr;assert te.any();model=sup._model(20261011+kfold,model_type='legacy_l2',C=1.,l1_ratio=None);model,ok=sup._fit_checked(model,x.loc[tr,feats[:k]],y[tr],sup._class_balanced_weights(y[tr]));assert ok;pred[te]=model.predict_proba(x.loc[te,feats[:k]])[:,1];metric=met(y[te],v.prediction.to_numpy()[te]);qf=fold[(fold.study==s)&(fold.configuration=='review')&(fold.panel==panel)&(fold.fold==kfold)].iloc[0];eq(metric,[qf.AP,qf.ROC_AUC]);fm.append(metric)
  eq(pred,v.prediction,1e-7);eq(np.mean(fm,axis=0),[q.fold_AP_mean,q.fold_ROC_AUC_mean]);eq(np.std(fm,axis=0,ddof=1),[q.fold_AP_SD,q.fold_ROC_AUC_SD]);
  if panel=='Full-7':eq(v.prediction,x.Supervised)
 print('[PASS] principal and three frozen-fold model refits:',s)
# Recomputed probabilities may differ at floating point ties; use frozen probabilities for published AP/AUC.
rm=pd.read_csv(r/'TableS2_radius_metrics.csv');scores={}
for q in json.loads((r/'SOURCE_PROVENANCE.json').read_text()):
 s=q['study'];w=q['radius_bp'];name=f'{s}_{w}.csv.gz';assert sha(repo/'modules/priority.py')==q['scoring_code_sha256'];assert all(v['N']==50 for v in q['conditions'].values());d=pd.read_csv(r/'inputs'/name).set_index('pair_id');x=pd.read_csv(r/'scoring_inputs'/name);assert d.index.is_unique and x.pair_id.is_unique and set(x.pair_id)==set(d.index);v=pr.add_adaptive_priority_score(x,case=q['case'],control=q['control'],annotation_policy=q['annotation_policy']).set_index('pair_id').loc[d.index];eq(v.adaptive_priority_score,d.adaptive_priority_score);l=d[d.label.isin([0,1])];pred=pd.read_csv(r/'predictions'/name).set_index('pair_id');assert set(pred.index)==set(l.index);pred=pred.loc[l.index];eq(pred.full_N50_ADPS,l.adaptive_priority_score);eq(pred.label,l.label);z=rm[(rm.study==s)&(rm.radius_bp==w)].iloc[0];assert (len(d),int(l.label.sum()),int((l.label==0).sum()))==(z.candidate_n,z.positive,z.negative);eq(met(l.label,l.adaptive_priority_score),[z.AP,z.ROC_AUC]);scores[s,w]=d.adaptive_priority_score
for q in pd.read_csv(r/'TableS2_shared_rank_stability.csv').itertuples(index=False):
 u,v=scores[q.study,q.radius_1].align(scores[q.study,q.radius_2],join='inner');assert len(u)==q.shared_candidates;eq(u.corr(v,method='spearman'),q.spearman)
assert len(scores)==9;print('[PASS] nine radius scoring replays and rank stability')
# S7 shared-locus refit and archived predictions
z=pd.read_csv(b/'05_shared_locus_cv/Z22_OOF_FOLD_AND_SHARED_LOCUS_AUDIT.csv');x=pd.read_csv(n/'inputs/Z22_184962.csv.gz').set_index('pair_id').loc[z.pair_id].reset_index();y=x.label.astype(int);pred=np.zeros(len(z));eq(y,z.label)
for k in range(1,6):
 tr=z.strict_fold.ne(k);te=~tr;assert set(z.loc[tr,'shared_arm_component']).isdisjoint(z.loc[te,'shared_arm_component']);m,ok=sup._fit_checked(sup._model(20260728+k,model_type='legacy_l2',C=1.,l1_ratio=None),x.loc[tr,feats],y[tr],sup._class_balanced_weights(y[tr]));assert ok;pred[te]=m.predict_proba(x.loc[te,feats])[:,1]
eq(pred,z.strict_oof_prediction,1e-7);q=pd.read_csv(tab/'TableS7.csv').set_index('grouping');eq(met(y,z.strict_oof_prediction),q.loc['shared_locus',['AP','ROC_AUC']].astype(float));eq(met(y,x.Supervised),q.loc['benchmark_assigned',['AP','ROC_AUC']].astype(float));print('[PASS] S7 shared-locus model refit')
for q in json.loads((t/'input_provenance.json').read_text()):assert sha(t/q['archived_input'])==q['archived_input_sha256']
subprocess.run([sys.executable,str(b/'scripts/verify_transfer_metrics.py'),'--transfer',str(t)],check=True)
if a.transfer_replay:
 keys=['evaluation','train','test','panel','pair_id'];u=pd.read_csv(t/'all_predictions.csv');v=pd.read_csv(a.transfer_replay/'all_predictions.csv');j=u.merge(v,on=keys,how='outer',suffixes=('_archived','_replay'),validate='one_to_one',indicator=True);assert j._merge.eq('both').all();assert j.group_id_archived.eq(j.group_id_replay).all();eq(j.label_archived,j.label_replay);eq(j.prediction_archived,j.prediction_replay,1e-7);eq(j.original_ADPS_archived,j.original_ADPS_replay,1e-10);print('[PASS] full transfer replay:',len(j),'predictions')
print('PASS: processed-input reproduction checks; no raw FASTQ or BLAST rerun')
