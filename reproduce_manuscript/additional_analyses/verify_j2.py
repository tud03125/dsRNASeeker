"""Compare J2 candidate labels to the assay statistics. Reduced data contain pair-level statistics only."""
from pathlib import Path
import pandas as pd,numpy as np,sys
def rule(t):
    c,f,i,j,m=(t[k] for k in ['case_enrichment_logFC','case_enrichment_FDR','interaction_logFC','interaction_FDR','max_CPM'])
    p=(f<=.05)&(c>=1)&(i>=.5)&(j<=.20)
    n=(~p)&(m>=1)&(c<=0)&(i<=0)&(f>=.20)
    return pd.Series(np.select([p,n],[1.,0.],default=np.nan),index=t.index)
def load(p):
    x=pd.read_csv(p,sep='\t').set_index('pair_id')
    assert x.index.is_unique and x.index.notna().all()
    return x
def verify(repo,folder):
    R=repo/'reproduce_manuscript/benchmark_sensitivity'
    import hashlib,gzip
    h=pd.read_csv(R.parent/'data/label_definitions_exact.tsv',sep='\t')
    x=h[h.benchmark.str.contains('244103')].iloc[0]
    program=folder/'build_rip_pair_ground_truth_general.R'
    if program.exists():
        assert hashlib.sha256(program.read_bytes()).hexdigest()==x.source_1_sha256
    p=folder/'J2_original_statistics.tsv.gz'
    assert hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()==x.source_2_sha256
    d=load(p)
    anchor=rule(d)
    np.testing.assert_allclose(anchor,d.label,equal_nan=True,rtol=0,atol=0)
    print('PASS J2 original assay statistics and thresholds, 18,617 pairs')
    assert len(anchor)==18617
    union=folder/'J2_union_statistics.tsv.gz'
    if union.is_file():
        y=rule(load(union))
        assert anchor.index.isin(y.index).all()
        y.loc[anchor.index]=anchor
    else:y=anchor
    for radius in ([1000,2000,5000] if union.is_file() else [1000]):
        x=pd.read_csv(R/f'02_radius/inputs/J2_{radius}.csv.gz').set_index('pair_id')
        assert x.index.is_unique and x.index.isin(y.index).all()
        if radius==5000:assert set(x.index)|set(anchor.index)==set(y.index)
        np.testing.assert_allclose(x.label,y.loc[x.index],equal_nan=True,rtol=0,atol=0)
        if radius==1000:
            a=pd.read_csv(R/'01_benchmarks/inputs/J2_244103.csv.gz').set_index('pair_id')
            assert set(a.index)==set(x.index) and len(x)==14089
            np.testing.assert_allclose(a.label,anchor.loc[a.index],equal_nan=True,rtol=0,atol=0)
        print('PASS J2 assay-statistics projection',radius,'bp',len(x),'candidate states',x.label.notna().sum(),'labeled')
    if not union.is_file():print('LIMIT J2 2/5 kb use released labels only. The separate union statistics were unavailable.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Disable Python optimization')
    verify(Path(sys.argv[1]),Path(__file__).parent/'label_support')
