"""Pick 60 random-window audit windows from the 4 groups of Figure 10 for a re-check in the audit tool.
Per group: windows where miniML and the audit disagree (most missed + false markers first, one window per recording, both holdings
represented) plus a few windows with no disagreement as controls. K-Glu + gabazine: all 11 random windows."""
import pandas as pd, numpy as np
G=pd.read_csv('audit_groups_windows.csv'); rng=np.random.default_rng(11)
GR=['I: KCl + DNQX/AP5, -60 mV','I: Cs, 0 and +10 mV','E: K-Glu + gabazine, -60 mV','E: Cs, -80 and -70 mV']
R=G[(G.why=='random')&G.group.isin(GR)].copy(); R['miss']=R.truth-R.mini_tp; R['fp']=R.mini_markers-R.mini_tp; R['disc']=R.miss+R.fp
N={GR[0]:16,GR[1]:17,GR[2]:11,GR[3]:16}; NC={GR[0]:5,GR[1]:5,GR[2]:0,GR[3]:5}
out=[]
for g in GR:
    x=R[R.group==g].copy()
    if N[g]>=len(x): sel=x; sel['role']=np.where(sel.disc>0,'disagreement','control'); out.append(sel); continue
    nd=N[g]-NC[g]
    d=x[x.disc>0].sample(frac=1,random_state=3).sort_values('disc',ascending=False,kind='stable').drop_duplicates('file')
    # round-robin over holdings so each holding is represented in proportion
    hs=sorted(d.holding.unique()); q={h:d[d.holding==h].reset_index(drop=True) for h in hs}; pick=[]; i=0
    while len(pick)<nd and any(len(q[h])>i for h in hs):
        for h in hs:
            if len(q[h])>i and len(pick)<nd: pick.append(q[h].iloc[i])
        i+=1
    s=pd.DataFrame(pick); s['role']='disagreement'
    c=x[(x.disc==0)&~x.window.isin(s.window)&~x.file.isin(s.file)]; 
    c=c.sample(n=min(NC[g],len(c)),random_state=5); c['role']='control'
    out.append(pd.concat([s,c]))
S=pd.concat(out)
# interleave groups so any first N windows cover all groups
S['k']=S.groupby('group').cumcount(); S['ordkey']=S.k+S.group.map({g:i/10 for i,g in enumerate(GR)})
S=S.sort_values('ordkey')
S[['window','group','holding','file','dur','truth','mini_tp','mini_markers','miss','fp','role']].to_csv('recheck60_windows.csv',index=False)
print(len(S)); print(S.groupby(['group','role']).size()); print(S.groupby(['group','holding']).size())
