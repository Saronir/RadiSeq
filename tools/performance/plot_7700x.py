"""Reproduce the phase 6 paired figure from the reported Ryzen trial rates."""
from pathlib import Path
import csv
import statistics as stats
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D

source=Path(__file__).resolve().parent/'results/phase6-7700x-paired.csv'
with source.open() as f:
    data=[r for r in csv.DictReader(f) if int(r['round'])>0]
assert [int(r['round']) for r in data]==list(range(1,7))
assert all(int(r['pairs_per_tool'])==8000000 for r in data)
assert [r['first'] for r in data]==['NGSNGS','RadiSeq']*3
a=[float(r['radiseq_mbps']) for r in data]
b=[float(r['ngsngs_mbps']) for r in data]
d=[x-y for x,y in zip(a,b)]
print(f'Medians {stats.median(a):.2f} and {stats.median(b):.2f} Mbp/s')
print(f'Mean paired difference {stats.mean(d):+.2f} Mbp/s, RadiSeq won {sum(x>0 for x in d)}/6')
ink='#132f3e'
muted='#455e6d'
teal='#00776c'
blue='#385a9b'
grid='#e1e7ea'
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'text.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.spines.bottom':False,'xtick.color':muted,'ytick.color':ink,
    'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(11.4,6.25),facecolor='white')
def text(x,y,s,size=10,color=ink,bold=False,**kw):
    fig.text(x,y,s,fontsize=size,color=color,fontweight='bold' if bold else 'regular',**kw)
text(.05,.937,'RADISEQ    /    PAIRED-END WGS     •     RYZEN 7 7700X',10,teal,True)
text(.05,.858,'RadiSeq and NGSNGS each led three of six rounds',19,ink,True)
text(.05,.804,'16 logical CPUs    •    120 Mb synthetic reference    •    20×    •    8 million pairs per run    •    2 × 150 bp    •    Plain FASTQ',10.2,muted)
text(.115,.703,'A   End-to-end throughput',12,ink,True)
text(.65,.703,'B   RadiSeq minus NGSNGS',12,ink,True)
ax=fig.add_axes([.115,.235,.455,.415])
diff=fig.add_axes([.65,.235,.30,.415])
for p in (ax,diff):
    p.set_ylim(6.54,.46)
    p.set_yticks(range(1,7))
    p.tick_params(length=0,pad=7)
    p.grid(axis='x',color=grid,lw=.8)
    p.set_axisbelow(True)
    p.set_xlabel('Million bases per second',labelpad=9,color=muted)
ax.set_yticklabels([f'Round {i}' for i in range(1,7)])
diff.set_yticklabels([])
ax.set_xlim(654,718)
ax.xaxis.set_major_locator(MultipleLocator(10))
diff.set_xlim(-50,50)
diff.xaxis.set_major_locator(MultipleLocator(20))
diff.axvline(0,color=muted,lw=1)
for i,(x,y,z) in enumerate(zip(a,b,d),1):
    ax.plot([x,y],[i,i],color='#b5c3cc',lw=2)
    ax.plot(x,i,'o',ms=8,mec='white',mew=1,mfc=teal)
    ax.plot(y,i,'D',ms=7,mec='white',mew=1,mfc=blue)
    c=teal if z>0 else blue
    diff.barh(i,z,height=.37,color=c)
    diff.text(z+(1.6 if z>0 else -1.6),i,f'{z:+.2f}'.replace('-','−'),va='center',
              ha='left' if z>0 else 'right',color=c,weight='bold',fontsize=9)
fig.legend([Line2D([],[],marker=m,ms=7,ls='',color=c) for m,c in [('o',teal),('D',blue)]],
    [f'RadiSeq dev    {stats.median(a):.2f} median',f'NGSNGS    {stats.median(b):.2f} median'],
    loc='center left',bbox_to_anchor=(.106,.667),frameon=False,ncol=2,fontsize=9.5,
    handletextpad=.35,columnspacing=1.6,borderaxespad=0)
text(.65,.659,'Positive values favor RadiSeq.',9.5,muted)
fig.add_artist(Line2D([.05,.95],[.128,.128],transform=fig.transFigure,color=grid,lw=1))
text(.05,.081,'Execution order alternated. One warmup per tool was excluded. Timings cover launch through process exit.',9.6,muted)
text(.05,.04,'RadiSeq used HiSeq2500 v150 and NGSNGS used L150 empirical. Error models and output sizes can differ.',9.6,muted)
fig.savefig(sys.argv[1] if len(sys.argv)>1 else 'RadiSeq-7700X-paired.pdf',dpi=180)
