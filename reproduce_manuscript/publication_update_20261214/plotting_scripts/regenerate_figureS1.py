#!/usr/bin/env python3
"""Redraw Figure S1 from final TableS2.csv; no numerical reanalysis."""
import argparse,csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
p=argparse.ArgumentParser();p.add_argument('--table',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
with a.table.open() as f: rows=list(csv.DictReader(f))
studies=['FLAG-ZBP1','J2','Z22']; labels=['FLAG 308489','J2 244103','Z22 184962']; colors=['#1f77b4','#ff7f0e','#2ca02c'];markers=['o','s','^']; radii=[1000,2000,5000]
assert len(rows)==9 and {(r['study'],int(r['radius_bp'])) for r in rows}=={(s,n) for s in studies for n in radii}
assert all(r['configuration']=='Null-Z N=50; IntaRNA enabled' for r in rows)
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.titleweight':'bold','axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
fig,ax=plt.subplots(2,2,figsize=(7.4,7.6),layout='constrained');fig.get_layout_engine().set(h_pad=.07,w_pad=.08,hspace=.08,wspace=.08)
for s,l,c,m in zip(studies,labels,colors,markers):
 rr=sorted([r for r in rows if r['study']==s],key=lambda r:int(r['radius_bp'])); x=[int(r['radius_bp'])/1000 for r in rr]
 ax[0,0].plot(x,[int(r['candidate_n']) for r in rr],color=c,marker=m,lw=1.8,ms=6)
 for panel,key in [(ax[0,1],'AP'),(ax[1,0],'ROC_AUC')]:
  for xx,r in zip(x,rr):
   hollow=s=='Z22' and xx<5
   panel.plot(xx,float(r[key]),marker=m,ls='none',ms=7.5,color=c,markerfacecolor='white' if hollow else c,markeredgewidth=1.5)
for panel,title,ylabel in [(ax[0,0],'A  Candidate-pair enumeration','Candidate pairs (log scale)'),(ax[0,1],'B  Average precision','AP'),(ax[1,0],'C  ROC-AUC','ROC-AUC')]:
 panel.set_title(title,loc='left');panel.set_xticks([1,2,5]);panel.set_xlim(.7,5.3);panel.set_xlabel('Maximum TE-pair distance (kb)');panel.set_ylabel(ylabel)
ax[0,0].set_yscale('log');ax[0,1].set_ylim(-.03,1.02);ax[1,0].set_ylim(-.03,1.02);ax[1,0].axhline(.5,color='gray',ls='--',lw=1)
rho=[float(next(r['rho_1_vs_5kb'] for r in rows if r['study']==s and int(r['radius_bp'])==5000)) for s in studies]
b=ax[1,1].bar(range(3),rho,color=colors[0],width=.74);ax[1,1].set_xticks(range(3),labels);ax[1,1].tick_params(axis='x',labelsize=8);ax[1,1].set_ylim(0,1.12);ax[1,1].set_ylabel('Spearman ρ');ax[1,1].set_title('D  Rank stability: 1 vs 5 kb',loc='left');ax[1,1].bar_label(b,labels=[f'{r:.4f}' for r in rho],padding=3,fontsize=9)
# reserve top row for the shared legend using a title-like figure artist
fig.legend(handles=[Line2D([0],[0],color=c,marker=m,lw=1.8,label=l) for c,m,l in zip(colors,markers,labels)],loc='upper center',bbox_to_anchor=(.5,1.03),ncol=3,frameon=False,fontsize=9)
for ext,dpi in [('png',350),('tif',1200),('pdf',None),('svg',None)]:
 kw=dict(bbox_inches='tight',pad_inches=.10,facecolor='white');
 if dpi:kw['dpi']=dpi
 if ext=='tif':kw['pil_kwargs']={'compression':'tiff_lzw'}
 fig.savefig(a.out/f'FigureS1.{ext}',**kw)
print('PASS: Figure S1 redrawn from nine final radius records; no metrics changed')
