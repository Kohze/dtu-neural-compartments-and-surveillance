from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
pairs=read('SRP580272_full_matched_nmd_pairs.tsv').query('annotation=="M21" and min_arm==0')
obs=read('SRP580272_full_decay_gene_results.tsv.gz').set_index('gene')
meta=read('SRP580272_full_matched_nmd_samples.tsv').query('annotation=="M21" and min_arm==0')
def rates(role):
 g=obs.loc[pairs[role]]
 x=g[meta.gsm+'_a'].values;y=g[meta.gsm+'_b'].values
 return 100*np.where(pairs[role+'_orientation'].values[:,None]>0,x,y)/(x+y)
d=rates('target')-rates('control')
ko=np.where(meta.genotype=='KO')[0];wt=np.where(meta.genotype=='WT')[0]
def excess(k,w):return d[:,list(k)].mean(axis=1)-d[:,list(w)].mean(axis=1)
full=excess(ko,wt)
assert np.allclose(full,100*(pairs.target_change-pairs.control_change))
save(pd.DataFrame(dict(target=pairs.target,control=pairs.control,excess=full)),'01_pairs')
def stats(x):return x.mean(),np.median(x),np.sort(x)[:-10].mean(),(x>0).sum()
perms=[]
for k in combinations(range(8),4):
 w=sorted(set(range(8))-set(k))
 perms.append([','.join(meta.gsm.iloc[list(k)]),set(k)==set(ko),*stats(excess(k,w))])
cols=['mean','median','drop10','positive']
z=pd.DataFrame(perms,columns=['KO','actual']+cols)
save(z,'01_permutations')
print('UPF',stats(full), (z[cols].ge(np.array(stats(full))-1e-8)).sum().values)
omit=pd.DataFrame([[meta.gsm.iloc[i],meta.gsm.iloc[j],*stats(excess(ko[ko!=i],wt[wt!=j]))] for i,j in product(ko,wt)],columns=['out_ko','out_wt']+cols)
print(omit[cols].agg(['min','max']));save(omit,'01_omit')

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['Omitting two mice at a time','Removing the ten largest differences'],[[.104,.2,.336,.57],[.635,.2,.325,.57]])
h=file('01_omit').pivot(index='out_ko',columns='out_wt',values='mean')
sub(a1,'Matched excess (percentage points)')
a1.grid(False);a1.imshow(h.values,aspect='auto',cmap=LinearSegmentedColormap.from_list('teal',[light,teal]),vmin=6.7,vmax=7.8)
a1.set(xticks=range(4),xticklabels=[x[-3:] for x in h.columns],yticks=range(4),yticklabels=[x[-3:] for x in h.index],xlabel='Omitted wild type',ylabel='Omitted knockout')
for (i,j),val in np.ndenumerate(h.values):a1.text(j,i,f'{val:.2f}',ha='center',va='center',color='white' if val>7.23 else navy,weight='bold')
for x in [.5,1.5,2.5]:
 a1.axhline(x,color='white',lw=1);a1.axvline(x,color='white',lw=1)
g=file('01_pairs').excess.sort_values().values
sub(a2,'16 overlapping subsets per row')
horiz(a2);h=file('01_omit')
for i,(k,c,val) in enumerate([('mean',teal,g.mean()),('drop10',plum,g[:-10].mean())]):
 y=1-i
 for j,v in enumerate(sorted(h[k])):dots(a2,v,y+(j-7.5)*.032,c,s=17)
 a2.plot(val,y-.34,'D',ms=5,color=navy)
 a2.text(val-.29,y-.34,f'{val:+.2f}',ha='right',va='center',weight='bold')
a2.set(xlim=(0,8.5),xticks=[0,2,4,6,8],ylim=(-.57,1.52),yticks=[0,1],yticklabels=['Top 10\nremoved','All pairs'],xlabel='Excess change (percentage points)')
a2.text(.02,.94,'◆  All eight mice',transform=a2.transAxes,fontsize=8,fontfamily='DejaVu Sans',va='top')
end(1)
