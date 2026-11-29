"""Two graphs for the K-gluconate -60/0 mV report: EPSC frequency and IPSC frequency at -60, 0 and +5 to +15 mV.
One dot per cell (mean of that cell's recordings at that holding). miniML, unchanged settings, both directions.
Stars: Mann-Whitney vs -60 mV (and 0 vs +5..+15), Holm-corrected within panel; bracket only if significant."""
import sys; sys.path.insert(0,'/home/claude/work/style')
import numpy as np, pandas as pd
from scipy import stats
import figstyle as fs
import matplotlib.pyplot as plt
fs.setup()
c=pd.read_csv('k60_epsc_ipsc_per_cell.csv'); c=c[c.cellkey!='20261106_s3_c2']   # 6 Nov cell 2 left out (as in Figure 2)
G=[('-60 mV','-60',fs.BL),('0 mV','0',fs.RD),('+5 to +15 mV','+5 to +15',fs.OC)]
def stars(p): return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else 'ns'
def holm(ps):
    o=np.argsort(ps); adj=np.empty(len(ps)); run=0
    for r,i in enumerate(o): run=max(run,(len(ps)-r)*ps[i]); adj[i]=min(1,run)
    return adj
out=[]; res=[]
for meas,lab,fn,tag in (('epsc','EPSC frequency (Hz, inward events)','K60_fig_EPSC_frequency.png','EPSC'),
                        ('ipsc','IPSC frequency (Hz, outward events)','K60_fig_IPSC_frequency.png','IPSC')):
    v={g:c[c.grp==g][meas].values for g,_,_ in G}
    pairs=[('-60 mV','0 mV'),('-60 mV','+5 to +15 mV'),('0 mV','+5 to +15 mV')]
    p=np.array([stats.mannwhitneyu(v[a],v[b],alternative='two-sided').pvalue for a,b in pairs]); pa=holm(p)
    for (a,b),pp,pq in zip(pairs,p,pa): res.append((tag,a,b,len(v[a]),len(v[b]),pp,pq,stars(pq)))
    fig,ax=plt.subplots(figsize=(5.4,5.1))
    groups=[(f'{t}',v[g],col) for g,t,col in G]
    hi=2.0; fs.box_panel(ax,groups,(0,hi),lab,'',xlabel='Command holding (mV)')
    # significance brackets (only significant)
    y=1.72; xs={g:i for i,(g,_,_) in enumerate(G)}
    for (a,b),pq in zip(pairs,pa):
        if pq<.05:
            x1,x2=xs[a],xs[b]; ax.plot([x1,x1,x2,x2],[y-.03,y,y,y-.03],color='#333',lw=1)
            ax.text((x1+x2)/2,y+.01,stars(pq),ha='center',va='bottom',fontsize=11); y+=.14
    ax.set_ylim(0,hi)
    fs.legend(ax,loc='center right',anchor=(1.0,.58))
    fs.foot(fig,'miniML (unchanged settings). Stars: Mann-Whitney, Holm-corrected within panel;\nbracket shown only if significant, ns otherwise (see text).\n6 Nov cell 2 (EPSC 7.5 Hz at -60 mV) left out, as in Figure 2.',y=.005)
    fs.save(fig,'/mnt/user-data/outputs/'+fn,rect=(0,.10,1,1)); out.append(fn)
r=pd.DataFrame(res,columns=['measure','group_a','group_b','n_a','n_b','p_MWU','p_Holm','stars']); r.to_csv('k60_epsc_ipsc_stats.csv',index=False); print(r.round(3).to_string())
s=c.groupby('grp')[['epsc','ipsc']].agg(['count','mean','median',lambda x:np.percentile(x,25),lambda x:np.percentile(x,75),'min','max']).round(3)
s.to_csv('k60_epsc_ipsc_box_stats.csv'); print(s.to_string())
