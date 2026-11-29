"""EPSC (inward) and IPSC (outward) miniML frequency per recording and per cell at -60, 0 and +5..+15 mV.
Original run: -60 inward, >=0 outward (k60_master_table f_neg/f_pos). Missing direction: miss/*.summary.json
(same GC_lstm_model, hash 0924f40b, unchanged settings) from run_missing_dir.py."""
import pandas as pd, numpy as np, glob, json
m=pd.read_csv('k60_master_table.csv')
m=m[m.label_status!='contradicted by cap check'].copy()
m['cellkey']=m.date.astype(str)+'_s'+m.slice.astype(str)+'_c'+m.cell.astype(str)
rows=[]
for p in glob.glob('miss/*.summary.json'):
    s=json.load(open(p)); rows.append((s['new_name'],s['direction'],s['n_events'],s['frequency_Hz']))
x=pd.DataFrame(rows,columns=['new_name','d','n','f']).pivot(index='new_name',columns='d',values=['n','f'])
x.columns=['_'.join(c) for c in x.columns]; x=x.reset_index()
m=m.merge(x,on='new_name',how='left')
neg60=m.holding_command_mV<=-55
m['epsc_Hz']=np.where(neg60,m.f_neg,m.f_negative)
m['ipsc_Hz']=np.where(neg60,m.f_positive,m.f_pos)
m['grp']=np.select([neg60,m.holding_command_mV==0],['-60 mV','0 mV'],'+5 to +15 mV')
assert m.epsc_Hz.notna().all() and m.ipsc_Hz.notna().all()
m[['new_name','cellkey','grp','holding_command_mV','duration_s','epsc_Hz','ipsc_Hz','label_status']].to_csv('k60_epsc_ipsc_per_recording.csv',index=False)
c=m.groupby(['grp','cellkey']).agg(epsc=('epsc_Hz','mean'),ipsc=('ipsc_Hz','mean'),nrec=('epsc_Hz','size'),hold=('holding_command_mV','median')).reset_index()
c.to_csv('k60_epsc_ipsc_per_cell.csv',index=False)
print(c.groupby('grp')[['epsc','ipsc']].agg(['count','median','mean','min','max']).round(3).to_string())
print(c[c.grp!='-60 mV'].round(3).to_string())
print(c[c.grp=='-60 mV'].sort_values('ipsc').tail(5).round(2).to_string()); print(c[c.grp=='-60 mV'].sort_values('epsc').tail(3).round(2).to_string())
