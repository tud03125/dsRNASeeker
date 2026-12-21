import sys,hashlib,csv,pandas as pd
from pathlib import Path
D=Path(sys.argv[1])/'reproduce_manuscript/extended_data'; O=Path(sys.argv[2])
for x in csv.DictReader((D/'SHA256_MANIFEST.tsv').open(),delimiter='\t'):
    assert hashlib.sha256((D/x['path']).read_bytes()).hexdigest()==x['sha256']
book=next(D.glob('DataS5*.xlsx'))
for n in range(10,14):
    source=next((O/('original' if n<12 else 'review')).glob('TableS'+str(n)+'*.csv'))
    for frame in (pd.read_csv(D/'DataS5_source_tables'/source.name),pd.read_excel(book,sheet_name=n-1)):
        pd.testing.assert_frame_equal(pd.read_csv(source),frame,check_exact=False,check_dtype=False,rtol=0,atol=1e-9)
print('PASS independent branch workbook and CSV review')
if not __debug__:raise SystemExit('Disable Python optimization')
target=D.parent/'benchmark_sensitivity'/'01_benchmarks'
files=sorted((O/'benchmarks').glob('*.csv'))
assert len(files)==8
for p in files:
    pd.testing.assert_frame_equal(pd.read_csv(p),pd.read_csv(target/p.name),check_dtype=False,check_exact=False,rtol=0,atol=1e-9)
print('PASS eight principal CSV comparisons including paired bootstrap and tie-aware precision')
import numpy as np
main=pd.read_csv(target/'ALL_CHANNELS_AND_STRICT_SUBSET.csv')
abl=pd.read_csv(D/'DataS5_source_tables/TableS11_score_ablation.csv')
fig=pd.read_csv(O/'original/Figure2_metrics.csv')
methods={'ADPS':'ADPS','Supervised ML':'Supervised','EER projected':'EER','dsRNAscan two-arm match':'dsRNAscan','TE expression alone':'case_expression_adps'}
studies={'FLAG_308489':'FLAG-ZBP1','J2_244103':'J2','Z22_184962':'Z22'}
assert not fig.duplicated(['study','method']).any() and len(fig)==18
for x in fig.itertuples():
    name=studies[x.study]
    if x.method=='Equal-weight mean': f=abl.loc[(abl.benchmark==name)&(abl.model=='Equal-weight mean, seven channels')]
    else: f=main.loc[(main.study==x.study)&(main['subset']=='all')&(main.method==methods[x.method])]
    assert len(f)==1,(x.study,x.method)
    np.testing.assert_allclose([x.AP,x.ROC_AUC],f[['AP','ROC_AUC']].values[0],rtol=0,atol=1e-9)
print('PASS 18 Figure 2 study-method rows, AP and ROC-AUC')
