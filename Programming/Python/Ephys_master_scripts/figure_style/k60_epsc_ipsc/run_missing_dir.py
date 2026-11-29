"""Run miniML (unchanged settings) in the direction NOT already run for the K-Glu -60/0/+10 report recordings.
-60 mV recordings: positive (IPSC); 0/+5/+10/+15 mV: negative (EPSC). Results go to k60/miss (master untouched)."""
import sys, time, json
from pathlib import Path
import pandas as pd
sys.path.insert(0,'/home/claude/work/run/scripts'); sys.path.insert(0,'/home/claude/work/miniML/core')
import ephys_master as em, miniml_batch_master as mb
import tensorflow as tf
root=Path('/mnt/user-data/uploads/Ephys pilot & practice')
model_path=Path('/home/claude/work/miniML/models/GC_lstm_model.h5')
h=mb.params_hash(mb.PARAMS, model_path); print('hash',h)
m=pd.read_csv('/home/claude/work/k60/k60_master_table.csv')
files=em.read_sheet(Path('/mnt/user-data/uploads/Ephys pilot & practice/Ephys_master.xlsx'),'files') if False else None
idx,dups=em.index_abf(root)
model=tf.keras.models.load_model(str(model_path))
out=Path('/home/claude/work/k60/miss'); out.mkdir(exist_ok=True)
k=int(sys.argv[1]); K=int(sys.argv[2]); lim=None
todo=[]
for _,r in m.iterrows():
    d='positive' if r.holding_command_mV<=-55 else 'negative'
    p=em.locate({'new_name':r.new_name,'date_header':str(r.date),'session':r.session,'cell':r.cell,'slice':r.slice},root,idx)
    todo.append((r,p,d))
todo=todo[k::K]
for i,(r,p,d) in enumerate(todo,1):
    t0=time.time()
    if p is None: print('MISSING',r.new_name,flush=True); continue
    try: st=mb.process({'new_name':r.new_name},p,d,model,mb.PARAMS,out,h)
    except Exception as e: st=f'ERROR {e}'
    print(f'[{i}/{len(todo)}] {r.new_name} {d} {st} {time.time()-t0:.0f}s',flush=True)
