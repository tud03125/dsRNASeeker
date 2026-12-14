#!/usr/bin/env python3
"""Usage: python render_three_figures.py PUBLICATION.zip output_directory"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import openpyxl
from PIL import Image
source=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':18,'axes.labelsize':20,'axes.titlesize':23,'xtick.labelsize':18,'ytick.labelsize':18,'axes.linewidth':1.2,'svg.fonttype':'path','figure.facecolor':'white','savefig.facecolor':'white'})
width=13.; dpi=600
ids=['FLAG_308489','J2_244103','Z22_184962']; labs=['FLAG-ZBP1','J2','Z22']
with ZipFile(source) as z:
    def read(name): return pd.read_csv(BytesIO(z.read('02_Tables_to_update/'+name+'.csv')))
    s4=read('TableS4'); s5=read('TableS5'); matrix=read('TableS6B')
    wb=openpyxl.load_workbook(BytesIO(z.read('03_Extended_Data/DataS5_benchmark_sensitivity_and_statistical_comparisons.xlsx')),read_only=True,data_only=True)
    rr=list(wb['Transfer screening'].values); transfer=pd.DataFrame(rr[1:],columns=rr[0]); wb.close()
def export(f,name):
    f.savefig(out/(name+'.svg'),format='svg')
    f.savefig(out/(name+'.png'),dpi=dpi)
    f.savefig(out/(name+'_preview.png'),dpi=100)
    plt.close(f)
    with Image.open(out/(name+'.png')) as im:
        assert im.width==7800, im.size
        print(name, im.size, im.info['dpi'])
def heat(ax,data,xt,yt,annot=22,rotation=0):
    cm=plt.get_cmap('viridis').copy(); cm.set_bad('#ededed')
    # pcolormesh emits vector rectangles, unlike imshow which embeds a raster.
    im=ax.pcolormesh(np.arange(data.shape[1]+1)-.5,np.arange(data.shape[0]+1)-.5,np.ma.masked_invalid(data),vmin=0,vmax=1,cmap=cm,shading='flat',edgecolors='none'); ax.set_facecolor('#ededed'); ax.invert_yaxis()
    ax.set_xticks(range(len(xt)),xt,rotation=rotation,ha='right' if rotation else 'center',rotation_mode='anchor')
    ax.set_yticks(range(len(yt)),yt)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v=data[i,j]; rgba=cm(v) if np.isfinite(v) else (0.93,)*3+(1,)
            luminance=.2126*rgba[0]+.7152*rgba[1]+.0722*rgba[2]
            ax.text(j,i,f'{v:.3f}' if np.isfinite(v) else '—',ha='center',va='center',fontsize=annot,color=('black' if luminance>.52 else 'white') if np.isfinite(v) else '#777777')
    return im
panels=['Core-3','Structure-5','Full-7']
fig,axs=plt.subplots(1,2,figsize=(width,width*1765/4204),layout='constrained')
for ax,metric,title in zip(axs,['AP','ROC_AUC'],['A  Average precision','B  ROC-AUC']):
    d=s4.pivot(index='study',columns='panel',values=metric).loc[ids,panels].to_numpy()
    im=heat(ax,d,panels,labs); ax.set_title(title)
fig.colorbar(im,ax=axs,shrink=.77,pad=.018,ticks=np.arange(0,1.01,.2)).solids.set_rasterized(False)
fig.suptitle('Effect of supervised evidence inputs on ranking performance',fontsize=23,fontweight='bold')
export(fig,'FigureS2')
fig,axs=plt.subplots(1,2,figsize=(width,width*1892/4204),layout='constrained')
for ax,metric,lo,hi,title,ylabel in zip(axs,['AP','ROC_AUC'],['AP_CI_low','AUC_CI_low'],['AP_CI_high','AUC_CI_high'],['A  Average precision','B  ROC-AUC'],['AP','ROC-AUC']):
    for k,(subset,label,c) in enumerate([('all','All labeled','#1f77b4'),('high_mapping_confidence','High mapping confidence','#ff7f0e')]):
        d=s5[s5.subset==subset].set_index('study').loc[ids]; v=d[metric].to_numpy(); err=np.array([v-d[lo].to_numpy(),d[hi].to_numpy()-v]); assert np.all(err>=0)
        ax.errorbar(np.arange(3)+(k-.5)*.24,v,yerr=err,fmt='o',markersize=11,elinewidth=2,capsize=6,capthick=1.8,color=c,label=label)
    ax.set(xlim=(-.42,2.42),ylim=(-.02,1.03),ylabel=ylabel,title=title,xticks=range(3),xticklabels=labs,yticks=np.arange(0,1.01,.2))
    ax.legend(loc='upper right',fontsize=14,framealpha=.95)
fig.suptitle('ADPS performance under stricter read-mapping criteria',fontsize=23,fontweight='bold')
export(fig,'FigureS4')
trids=['FLAG_308489','J2_244103','J2_220315','Z22_307540','Z22_184962']; trlabs=['FLAG-ZBP1\n308489','J2\n244103','J2\n220315','Z22\n307540','Z22\n184962*']
assert len(transfer)==20 and not transfer.duplicated(['train','test']).any()
arrays=[]
for col in ['full_AUC','full_AP']:
    a=transfer.pivot(index='train',columns='test',values=col).reindex(index=trids,columns=trids).to_numpy(); assert np.isfinite(a).sum()==20; arrays.append(a)
for i in range(5):
    for j in range(5):
        if i!=j:
            vals=matrix.iloc[i,j+1].split(' / ')
            assert vals==[f'{arrays[0][i,j]:.3f}',f'{arrays[1][i,j]:.3f}'],(i,j,vals)
fig,axs=plt.subplots(1,2,figsize=(width,width*2070/4204),layout='constrained')
for ax,a,title in zip(axs,arrays,['A  ROC-AUC','B  Average precision']):
    im=heat(ax,a,trlabs,trlabs,annot=18,rotation=30); ax.set_title(title); ax.set_xlabel('Testing study')
axs[0].set_ylabel('Training study')
fig.colorbar(im,ax=axs,shrink=.72,pad=.018,ticks=np.arange(0,1.01,.2)).solids.set_rasterized(False)
fig.suptitle('Between-study transfer of supervised dsRNASeeker candidate ranking (Full-7)',fontsize=18,fontweight='bold')
export(fig,'FigureS5')
