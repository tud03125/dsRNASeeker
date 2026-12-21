"""Check transfer exclusions from supplied reference sequences, arm map and saved BLAST alignments."""
from collections import defaultdict
from pathlib import Path
import pandas as pd, sys
if not __debug__: raise SystemExit("Use Python without -O")
D=Path(sys.argv[1])/'reproduce_manuscript/benchmark_sensitivity/03_transfer'
seq={}
for line in (D/'unique_reference_arms.fa').read_text().splitlines():
    if line.startswith('>'):
        key=line[1:].split()[0]
        assert key not in seq
        seq[key]=''
    else:seq[key]+=line.strip().upper()
def canonical(s):return min(s,s.translate(str.maketrans('ACGT','TGCA'))[::-1])
canon={k:canonical(s) for k,s in seq.items()}
assert len(set(canon.values()))==len(seq)
matches={(k,k) for k in seq}
for row in (D/'blast_arm_hits.tsv').read_text().splitlines():
    q,t,identity,*fields=row.split('\t')
    n,m,x,y,u,v=map(int,fields)
    assert len(seq[q])==n and len(seq[t])==m
    if float(identity)>=90 and (abs(x-y)+1)/n>=.8 and (abs(u-v)+1)/m>=.8:
        matches.update([(q,t),(t,q)])
ref=set(pd.read_csv(D/'EXACT_OR_NEAR_ARM_MATCHES.csv').itertuples(index=False,name=None))
assert matches==ref,(len(matches),len(ref),len(matches-ref),len(ref-matches))
arms=pd.read_csv(D/'ARM_MAPPING.csv')
by_study=defaultdict(set)
pairs=defaultdict(set)
short=set()
for r in arms.itertuples(index=False):
    assert r.length==len(seq[r.sequence_id])
    assert r.status in {'SHORT_ARM_EXACT_ONLY','OK'}
    by_study[r.study].add(r.sequence_id)
    pairs[r.study,r.pair_id].add(r.sequence_id)
    if r.status=='SHORT_ARM_EXACT_ONLY':short.add(r.sequence_id)
near={study:{b for a,b in matches if a in ids} for study,ids in by_study.items()}
review=pd.read_csv(D/'TRANSFER_SEQUENCE_SCREEN_PER_PAIR.csv')
assert len(review)==6184 and not review.duplicated(['train','test','pair_id']).any()
for r in review.itertuples(index=False):
    ids=pairs[r.test,r.pair_id]
    assert ids and r.test!=r.train
    call='EXACT_ARM_MATCH' if ids&by_study[r.train] else 'NEAR_ARM_MATCH' if ids&near[r.train] else 'UNRESOLVED' if ids&short else 'NO_MATCH_SCREENED'
    assert call==r.screen,(r,call)
print('PASS transfer sequence screen from existing hits and reference arms (no BLAST search)',review.screen.value_counts().to_dict())
