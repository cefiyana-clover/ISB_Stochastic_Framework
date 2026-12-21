"""Link printed numbers to their saved estimates. No network, GPU, or runtime required."""
from pathlib import Path
import csv, json, io, re
import numpy as np
root=Path(__file__).resolve().parents[1]
tex=(root/"The_Bioenergetic_Stability_Index.tex").read_text(encoding="utf-8")
def get(name):
    return (root/'data'/name).read_text(encoding='utf-8-sig')
def rows(name):
    return list(csv.DictReader(io.StringIO(get(name))))
def need(x,msg):
    if not x:raise ValueError(msg)
def printed(s):
    need(s in tex, "Not found in manuscript: "+s)
r=json.loads(get('results.json'))
run=json.loads(get('run.json'))
a3=json.loads(get("audit_summary.json"))
s=r['secondary']
paired=np.load(root/"data/paired_50000.npz",allow_pickle=False)
design=np.load(root/"data/design_50000.npz",allow_pickle=False)
for name,val in [('device_tasks',257716),('device_scheduled_steps',160719461344),('cpu_references_reused',175)]:
    need(run[name]==val,name)
    printed(f'{val:,}')
need(a3['production_routes']=={'K1':1688,'stream':256028},'routes')
need(not run['scientific_release'] and run['unresolved_guards']==0,'release')
for arm in ('I','II'):
    y=paired[arm+'_event']
    need(int(y.sum())=={'I':1190,'II':5092}[arm],arm)
    printed(f'{100*y.mean():.3f}'+r'\%')
    printed(f'{np.median(paired[arm+"_restricted"][y]):.4f}')
    printed(f'{paired[arm+"_Q"].mean():.8f}')
    c=np.bincount(design["stratum"],weights=y,minlength=20).astype(int).reshape(4,5)
    need(not c[:,:2].any(),"lower two bands")
    printed(f'{c[:,-1].sum():,}')
    need(not paired[arm+"_active"].any(),'open episodes')
delta=paired["II_event"].astype(int)-paired["I_event"].astype(int)
printed(f'{100*delta.mean():.3f} percentage points')
printed(f'{(paired["II_Q"]-paired["I_Q"]).mean():.8f}')
for x in rows("audit_master.csv"):
    if x["arm"]=="II-I" and x["endpoint"]=="event":
        for col in ("lower95","upper95","digital","iid"):
            printed(f'{100*float(x[col]):.3f}')
        printed(f'{100*float(x["se"]):.5f}')
        printed(f'{float(x["df"]):.2f}')
for x in rows("audit_PCQ.csv"):
    for col in ('mean','low','high'):printed(f'{float(x[col]):.6f}')
    need(x['official'].startswith('INCONCLUSIVE'),'decision')
for x in np.mean(r["marker"]["mse"],axis=1): printed(f'{x:.6f}')
for col in ('bm90','v90','both90','historical_f','release0','so100_sg100','so70_sg70','q1','q2'):printed(f'{abs(s["lever_delta"][col]):.5f}')
for x in s['ordered_bridge']:printed(f'{x:.6f}')
need(abs(sum(s['ordered_bridge'][:2])-s['ordered_bridge'][2])<1e-13,'bridge sum')
for k,v in s['map'].items():
    if k in ("flat","load_only"):printed(f'{v:.7f}')
    elif k!='uniform':printed(f'{v:.5f}')
panels=s['panels']
for name in ("COMMON25","OU1","OU10","OU100"):
    diff=panels[name+"/gain0"]["Q"]-panels[name+"/gain5"]["Q"]
    printed(f'{diff:.5f}')
for k,v in r['challenges']['switch'].items():
    if not k.startswith("PostR3/"):printed(f'{v["restricted"]:.2f}')
roots={x["case"]:x for x in rows('roots.csv')}
for field,n in [('A90',6),('A16',6),('Z',7)]:printed(f'{float(roots["turn"][field]):.{n}f}')
for name in ['high250','saddle250']:
    for f,decimal in [('A90',6),('lead',5)]: printed(f'{float(roots[name][f]):.{decimal}f}')
for row in rows("audit_FOLD_87.csv"):
    if row["level"]=="global": printed(f'{abs(float(row["pct"])):.2f}'+r'\%')
for row in rows("S6.csv"):
    if row["endpoint"] in ("linked","maximum"):
        for arm in ("ctl","mdd"):
            printed(row[arm+"_mean"]+r"\pm"+row[arm+"_sem"].rjust(3,'0'))
need(len(re.findall(r'\\fig\{',tex))==7,'figures')
need(len(re.findall(r'\\begin\{table\*?\}',tex))==2,'tables')
need(len(re.findall(r'\\bibitem\[',tex))==15,'bibliography')
print("PASS. Printed primary results, all five test rows, switches, selected controls, fixed roots, OCR and manuscript counts.")
print("This is a formatting and value check. It does not validate causality or the meaning of a reported contrast.")
