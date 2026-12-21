#!/usr/bin/env python3
"""Reconcile the original analyses against the public inputs and create separate sensitivity tables."""
import argparse,sys,hashlib,json
from pathlib import Path
import pandas as pd
import numpy as np
from PIL import Image
from sklearn.metrics import average_precision_score as ap, roc_auc_score as auc
import additional_analyses as aa
import additional_figures as af
here=Path(__file__).resolve().parent
if not __debug__: raise SystemExit("Do not use optimized Python (-O)")
def equal(x,y,tol=1e-10):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),atol=tol,rtol=0,equal_nan=True)
def indexed(df):
    assert df.pair_id.notna().all() and df.pair_id.is_unique
    return df.set_index('pair_id').sort_index()
def fold_audit(data,study,scheme):
    x=pd.concat([data[['pair_id','fold',c]].rename(columns={c:'arm'}) for c in ['A_TE_id','B_TE_id']])
    assert not x.isna().any().any()
    bad=x[x.groupby('arm').fold.transform('nunique')>1]
    return dict(study=study,split=scheme,n=len(data),arms_across_folds=bad.arm.nunique(),
                pairs_touching_these_arms=bad.pair_id.nunique())
def label_check(d,f,rerun=False):
    r=indexed(pd.read_csv(f,sep='\t'))
    v=indexed(d)
    assert r.index.equals(v.index) and len(v)==1760
    p=(r.case_enrichment_FDR<=.05)&(r.case_enrichment_logFC>=1)&(r.interaction_logFC>=.5)&(r.interaction_FDR<=.2)
    n=~p&(r.max_CPM>=1)&(r.case_enrichment_logFC<=0)&(r.interaction_logFC<=0)&(r.case_enrichment_FDR>=.2)
    expected=np.select([p,n],[1.,0.],np.nan)
    equal(v.label,expected,0)
    if rerun: equal(r.label,expected,0)
    assert (p.sum(),n.sum())==(18,53)
    print('PASS GSE293278 label states including unlabeled:',len(v),f.name)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--repo',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True,help='Parent of original, benchmarks and capture outputs')
    p.add_argument('--edge-result',type=Path)
    a=p.parse_args()
    root=a.repo.resolve(); R=root/'reproduce_manuscript'
    B=R/'benchmark_sensitivity'; N=B/'01_benchmarks'; M=B/'02_radius'; I=R/'input_root'
    O=a.out/'original'; T=a.out/'review'; T.mkdir(exist_ok=True)
    sys.path.insert(0,str(root))
    from modules import supervised_benchmark as sb
    ra=aa.load_repo_analysis(root)
    for f in sorted((here/'reference').glob('*.csv')):
        g=O/f.name
        pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(g),check_dtype=False,check_exact=False,rtol=0,atol=1e-9)
        print('PASS',f.name,'byte equal' if f.read_bytes()==g.read_bytes() else 'numeric match only')
    assert len(list((here/'reference').glob('*.csv')))==5
    for f in ('Figure2_revised.png','FigureS7_candidate_funnel.png'):
        with Image.open(O/f) as im:
            assert im.width>1000 and im.height>800
            print('PNG decoded',f,im.size); im.verify()
    for f in (a.out/'benchmarks').glob('*.csv'):
        pd.testing.assert_frame_equal(pd.read_csv(N/f.name),pd.read_csv(f),check_dtype=False,check_exact=False,rtol=0,atol=1e-9)
    assert len(list((a.out/'benchmarks').glob('*.csv')))==8
    cap,counts,link=af.funnel_counts(root)
    assert list(link.values())==[24,18,0,6,75]
    for rad,k in [(1000,11),(2000,12),(5000,16)]:
        c=pd.read_csv(a.out/'capture'/str(rad)/'candidate_generation_capture_summary.tsv',sep='\t').iloc[0]
        row=cap[cap.window_bp.eq(rad)].iloc[0]
        for field in ['n_positive_clusters','n_captured_by_candidate_arm','n_captured_by_pair_span','n_candidate_pairs']:
            assert c[field]==row[field]
        assert c.n_positive_clusters==158 and c.n_captured_by_candidate_arm==k
    print('PASS cluster counts, link to labeled pairs',link)
    for rec in json.loads((M/'SOURCE_PROVENANCE.json').read_text()):
        key=rec['study']+'_'+str(rec['radius_bp'])
        u=pd.read_csv(M/'inputs'/(key+'.csv.gz'))
        scores,_,_=aa.adaptive(u,aa.F,aa.gate(u))
        equal(scores,u.adaptive_priority_score,1e-12)
    def flag(w):
        u=indexed(pd.read_csv(M/'inputs'/('FLAG-ZBP1_'+str(w)+'.csv.gz')))
        return u[u.label.notna()][['label','adaptive_priority_score']]
    pd.testing.assert_frame_equal(flag(1000),flag(2000),atol=1e-12,rtol=0)
    print('PASS nine weight replays with rtol=0 and FLAG 1/2 kb concordance')
    by_fold=pd.read_csv(N/'OOF_predictions_comparison.csv.gz')
    s12=pd.read_csv(next(O.glob('TableS12*.csv')))
    s11=pd.read_csv(next(O.glob('TableS11*.csv')))
    t2=pd.read_csv(B/'tables/Table2A.csv')
    fold_rows=[]
    for study,name,rad in aa.STUDIES:
        u=pd.read_csv(N/'inputs'/(study+'.csv.gz'))
        v=indexed(u[u.label.isin([0,1])])
        # The mapping tables also carry an earlier ADPS column. Use only flags and pair IDs.
        tag={'FLAG-ZBP1':'GSE308489__w1000_standardized','J2':'GSE244103__w1000_standardized',
             'Z22':'GSE184962_4__w5000_expanded'}[name]
        mp=indexed(pd.read_csv(I/'mapping_confidence'/tag/'candidate_mapping_confidence.tsv',sep='\t'))
        base=indexed(u)
        assert base.index.equals(mp.index)
        equal(base.label,mp.label,0)
        tb=pd.read_csv(B/'tables/TableS5.csv')
        for sub,ss in [('all',v),('high_mapping_confidence',v.loc[mp.loc[v.index,'high_mapping_confidence'].eq(True)])]:
            entry=tb[(tb.study==study)&(tb.subset==sub)].iloc[0]
            assert (ss.label.eq(1).sum(),ss.label.eq(0).sum())==(entry.positive,entry.negative)
            est=[ap(ss.label,ss.ADPS),auc(ss.label,ss.ADPS)]
            equal(est,[entry.AP,entry.ROC_AUC])
            print('PASS Table S5 point estimates',name,sub,est)
        old=indexed(by_fold[(by_fold.study==study)&(by_fold.panel=='Full-7')&(by_fold.configuration=='review')])
        new=indexed(pd.read_csv(M/'predictions'/(name+'_'+str(rad)+'.csv.gz')))
        assert v.index.equals(old.index) and v.index.equals(new.index)
        equal(v.label,new.label,0); equal(v.label,old.label,0); equal(v.Supervised,old.prediction)
        equal(new.full_N50_ADPS,v.ADPS)
        for scheme,test in [('principal',old),('radius',new)]:
            audit=fold_audit(v.assign(fold=test.fold).reset_index(),name,scheme)
            fold_rows.append(audit)
            if scheme=='radius': assert audit['arms_across_folds']==0
        # Restriction inherits radius assignments from the authors' original script.
        # Only the all-pairs comparison row is changed here.
        mask=s12.benchmark.eq(name)&s12.subset.str.startswith('All candidates')
        assert mask.sum()==1
        s12.loc[mask,'subset']='All candidates, radius folds'
        s12.loc[mask,'Supervised_AP']=ap(v.label,new.full_N50_ML)
        s12.loc[mask,'Supervised_ROC_AUC']=auc(v.label,new.full_N50_ML)
        metrics=['AP','AP_CI_low','AP_CI_high','ROC_AUC','AUC_CI_low','AUC_CI_high']
        for t,s in [('ADPS','ADPS'),('Supervised','Supervised ML (held-out)')]:
            f=t2[(t2.study==study)&(t2.method==t)&(t2.subset=='all')]
            g=s11[(s11.benchmark==name)&(s11.model==s)]
            assert len(f)==len(g)==1
            equal(f[metrics],g[metrics],1e-9)
        if name=='FLAG-ZBP1':
            inv=u[u.genomic_orientation.eq('inverted')]
            top=inv[inv.ADPS.eq(inv.ADPS.max())]
            print('FLAG inverted candidates and top tie, positive/negative/unlabeled',len(inv),len(top),top.label.eq(1).sum(),top.label.eq(0).sum(),top.label.isna().sum())
    assert (s12.supervised_scored_n==s12.positive+s12.negative).all()
    s12.to_csv(T/'TableS12_matched_folds.csv',index=False)
    spec=next(x for x in sb.read_manifest(I/'supervised_input_expanded/supervised_benchmark_manifest.tsv',root) if x.dataset_id.startswith('GSE293278__'))
    d=pd.read_csv(spec.audit_table,sep='\t')
    label_check(d,here/'label_support/statistics.tsv')
    if a.edge_result: label_check(d,a.edge_result,True)
    assert d.case_expression_adps.eq(1).sum()==0 and d.group_id.eq(d.pair_id).all()
    equal(d.adaptive_priority_score,d[aa.F].mean(axis=1),1e-12)
    # Split only at the boundary between two duplicate-numbered repeat IDs.
    d[['A_TE_id','B_TE_id']]=d.pair_id.str.extract(r'^(.+?_dup[0-9]+)__(.+_dup[0-9]+)$')
    assert (d.A_TE_id+'__'+d.B_TE_id).eq(d.pair_id).all()
    d['component']=ra.groups(d)
    x=sb.normalize_audit_table(spec)
    md=json.loads((I/'supervised_benchmark_expanded/run_metadata.json').read_text())
    assert md['outer_folds']==5 and md['seed']==20260925
    mapped=I/'supervised_benchmark_expanded/same_study_oof_predictions.csv'
    o=pd.read_csv(mapped)
    o=indexed(o[o.dataset.eq(spec.dataset_id)&o.model.eq('fixed_l2_raw7')])
    assert set(x.pair_id)==set(o.index)
    lab=d[d.label.isin([0,1])].copy().reset_index(drop=True)
    assert x.pair_id.equals(lab.pair_id)
    equal(o.loc[x.pair_id,'label'],lab.label,0)
    lab['supervised_score']=o.loc[x.pair_id,'supervised_score'].to_numpy()
    refit,stats=sb.fixed_grouped_oof(x,outer_folds=5,seed=20260925)
    equal(refit,lab.supervised_score,1e-7)
    print('PASS 71 fixed-L2 predictions, max abs error',np.max(abs(refit-lab.supervised_score)))
    folds,method=sb._choose_cv_splits(x,x.label.astype(int),x.group_id.astype(str),cv_folds=5,random_state=20260925)
    lab['fold']=0
    for i,(_,te) in enumerate(folds,1): lab.loc[te,'fold']=i
    assert lab.fold.min()==1 and lab.fold.max()==5
    fold_rows.append(fold_audit(lab,'GSE293278','pair CV'))
    lab[['pair_id','A_TE_id','B_TE_id','component','label','fold','supervised_score']].to_csv(T/'GSE293278_group_and_fold_map.tsv',sep='\t',index=False)
    pd.DataFrame(fold_rows).to_csv(T/'shared_arm_checks.csv',index=False)
    names={'adaptive_priority_score':'ADPS','equal':'Equal-weight mean, seven channels',
        'struct':'Structure only (energetics + interface)','supervised_score':'Supervised ML (held-out)',**{c:ra.NAMES[c] for c in aa.F}}
    lab['equal']=lab[aa.F].mean(axis=1)
    lab['struct']=lab[['energy_adps','interface_adps']].mean(axis=1)
    ng,valid,boot=ra.resample(lab,list(names),'component',5000,20261204)
    pos_groups=lab[lab.label==1].component.nunique()
    print('S13 connected groups, positive-containing groups, valid draws',ng,pos_groups,valid)
    assert (ng,pos_groups)==(46,10)
    s13=pd.read_csv(next(O.glob('TableS13*.csv'))).set_index('score')
    assert len(s13)==len(names)
    for c,name in names.items():
        equal(s13.loc[name,['AP','ROC_AUC']],[ap(lab.label,lab[c]),auc(lab.label,lab[c])])
        q=np.quantile(boot[c],[.025,.975],axis=0)
        s13.loc[name,['AP_CI_low','AP_CI_high','AUC_CI_low','AUC_CI_high']]=q.T.ravel()
    s13['groups']=ng; s13['valid_resamples']=valid
    s13=s13.rename(index={'Supervised ML (held-out)':'Fixed L2, pair-level CV only'})
    s13.reset_index().to_csv(T/'TableS13_shared_arms.csv',index=False)
    print('PASS processed-input checks. See review/ for separate analyses. No raw-read rerun.')
if __name__=='__main__': main()
