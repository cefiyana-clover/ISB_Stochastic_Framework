"""Reproduce numerical statements from the saved data. No solver or remote access."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import t as student
from make_figures import DATA, check, rows, require, paired, design, report, ch

def near(a,b,label,atol=2e-12):
    if not np.allclose(a,b,atol=atol,rtol=0):
        raise ValueError(label)
def read(name):
    return json.loads((DATA/name).read_text(encoding="utf-8"))
def loss(x,y):
    # Separate 256/256 diagnostic. Solve the ridge normal equations independently.
    a=x[:256]
    b=y[:256]
    keep=np.ptp(a,axis=0)>0
    z=(x[:,keep]-a[:,keep].mean(0))/a[:,keep].std(0)
    u=z[:256]
    beta=np.linalg.solve(u.T@u+.01*len(b)*np.eye(u.shape[1]),u.T@(b-b.mean()))
    return np.mean((np.clip(b.mean()+z[256:]@beta,0,1)-y[256:])**2)
def graph():
    r=rows("roi.csv")
    xyz=np.array([[float(t[c]) for c in ("x_mm","y_mm","z_mm")] for t in r])
    right=np.array([t["hemisphere"]=="R" for t in r])
    different=right[:,None]!=right[None,:]
    def dist(a,b):
        return np.linalg.norm(a[:,None,:]-b[None,:,:],axis=-1)
    via=dist(xyz,np.array([[0,26,6],[0,-10,24],[0,-34,14]]))
    d=np.where(different,(via[:,None,:]+via[None,:,:]).min(-1),dist(xyz,xyz))
    factor=np.where(different,.15+.85*np.exp(-dist(xyz,xyz*[-1,1,1])/12),1.)
    w=factor*np.exp(-d/18)
    np.fill_diagonal(w,0)
    w/=w.sum(1).mean()+1e-12
    near(w,np.load(DATA/"W.npy",allow_pickle=False),"W",2e-14)
    near(w,w.T,"symmetry",2e-14)
    require(np.count_nonzero(np.triu(w,1))==10878,"pair count")
    return float(np.max(abs(w-np.load(DATA/"W.npy",allow_pickle=False))))
def paired_results():
    out={}
    for row in rows("audit_master.csv"):
        # Rebuild design variances in make_figures.check before checking intervals.
        if row["endpoint"] in ("event","Q","restricted"):
            mean=float(row["mean"])
            h=student.ppf(.975,float(row["df"]))*float(row["se"])
            near([mean-h,mean+h],[float(row[k]) for k in ("lower95","upper95")],"95% interval")
            out[row["endpoint"]+"_"+row["arm"]]=[mean,mean-h,mean+h]
    horizon=design["axes"][:,20:].sum(1)+450.
    for arm in ("I","II"):
        ev=paired[arm+"_event"]
        q=paired[arm+"_Q"]
        require(np.all((q>=0)&(q<=1)),"burden range")
        c=paired[arm+"_confirm_16_90_ticks"]
        r=paired[arm+"_recovery_16_90_ticks"]
        first=np.where(c>=0,c,np.inf).min(axis=1)
        near(np.minimum(1.,first/10/horizon),paired[arm+"_restricted"],"restricted")
        tied=(c==first[:,None])&(c>=0)
        require(np.all(((r>c)&(r/10<=horizon[:,None]))[tied]),"first-site recovery")
        near(tied.sum(1)>1,paired[arm+"_tied_first"],"ties")
        near((tied/np.maximum(1,tied.sum(1))[:,None]).mean(0),
             np.array(report["master"][arm]["first_share"])[[16,90]],"tie shares")
        out[arm+"_site_counts_including_ties"]=tied.sum(0).tolist()
        out[arm+"_tied_profiles"]=int((tied.sum(1)==2).sum())
        out[arm+"_last_band_events"]=int(ev[design["axes"][:,1]>=3.4].sum())
    discordant=int(np.sum(paired["I_event"]!=paired["II_event"]))
    require(discordant==4128,"discordance")
    out["minimum_errors_shared_deterministic_score"]=discordant
    diff=paired["II_Q"]-paired["I_Q"]
    near([sum(diff>0),sum(diff<0),sum(diff==0)],[5030,175,44795],"signs")
    require(np.all(paired["I_Q"][diff==0]==0),"zero burden")
    return out
def contrasts():
    a=read("independent_PCQ.json")
    require(a["null_pairs"]==64 and a["null_equal"],"null")
    processes=np.asarray(report["gain"]["process"])
    require(processes.shape==(4,8),"within-block extremes")
    mse=np.asarray(report["marker"]["mse"])
    values={"P06":np.asarray(report["gain"]["blocks"][0]),"P08":mse[0]-mse[1],
          "P09_D":abs(processes-processes[0]).max(axis=0),"P09_m":processes.min(axis=0),
          "PGEN":np.asarray(report["place"]["blocks"])}
    out={}
    for row in rows("audit_PCQ.csv"):
        k=row["metric"]
        b=values[k]
        near(b,a["statistics"][k]["blocks"],"held-out blocks "+k)
        h=student.ppf(1-.05/8,7)*b.std(ddof=1)/np.sqrt(8)
        bounds=np.array([b.mean(),b.mean()-h,b.mean()+h])
        near(bounds,[float(row[t]) for t in ("mean","low","high")],"held-out bounds "+k)
        out[k]=bounds.tolist()
    with np.load(DATA/"T14_inputs.npz",allow_pickle=False) as f:
        for step in (1,2,4):
            def arr(key):return f[f"f{step}_"+key]
            e=arr("effects")
            require(e.shape==(175,4),"T14 gain subset")
            y=arr("target")
            small=loss(arr("base"),y)-loss(arr("extended"),y)
            m=e.mean(0)
            v=[m[0],small,abs(m-m[0]).max(),m.min(),arr("spatial").mean()]
            near(v,[float(r["verify"+str(step)]) for r in rows("audit_PCQ.csv")],"grid")
            out["verification_grid_"+str(step)]=[float(i) for i in v]
    out["P08_relative_reduction_pct"]=100*(1-mse[1].mean()/mse[0].mean())
    return out
def diagnostics():
    v=rows("audit_FOLD_87.csv")
    flags={}
    for k in ("global","process","root"):
        sel=[a for a in v if a["level"]==k]
        flags[k]=[sum(float(a["S2_L4"])>float(a["S1_L4"]) for a in sel), len(sel)]
    require(flags=={"global":[2,3],"process":[5,12],"root":[17,72]},"RMS")
    dec=rows("audit_FOLD_17.csv")
    require(len(dec)==17 and all(float(a["delta_sum_other147"])<0 and float(a["delta_SSE"])>0 for a in dec),"ROI 90")
    require([sum(float(a[k])>0 for a in dec) for k in ("delta_L8","delta_S4")]==[13,11],"alternative references")
    alt=[a for a in rows("T15_ROI90_sensitivity.csv") if a["grid"]!="L4"]
    require([sum(int(a[k]) for a in alt) for k in ("n","change_timing_or_status","status_change","above_01")]==[34560,15,0,2],"time sensitivity")
    ev=rows("T15_events.csv")
    require(all(int(a["confirmed"])==49 and int(a["recovered"])==0 and int(a["confirm_any_change"])==0 for a in ev),"verification events")
    root=ch["fixed_root_controls"]
    totals=[sum(x["confirmed"] for k,x in root.items() if k.startswith(n)) for n in ("high","saddle")]
    require(totals==[6,222] and sum(x["n"] for x in root.values())==1536,"production roots")
    d=read("ISB_K4_P2_A2_H200.json")
    r=d["T18"]
    require(r["n"]==512 and r["duplicate_rejected"] and r["equal"] and
            r["archive"]==r["direct_hash"]==r["terminal_hash"] and not r["archived_frame_equal"]
            and not any(d["archive_build_equal"].values()),"T18 scope")
    v=rows("T13_T21_T22.csv")
    require(len(v)==78 and sum(r["trend"]=="decreasing" for r in v)==74,"outside FOLD")
    return {"FOLD_increases":flags,"high_and_saddle_events":totals,"T13_upper":1-(.05/8)**(1/512),
           "T18_state_match":r["equal"],"T18_frame_match":r["archived_frame_equal"]}
def empirical():
    r={k["endpoint"]:k for k in rows("S6.csv")}
    def ratio(k):return float(r[k]["mdd_mean"])/float(r[k]["ctl_mean"])
    linked,maximum=ratio("linked"),ratio("maximum")
    near([linked,maximum,linked/maximum],[float(rows("S6_contrast.csv")[0][k]) for k in ("linked","maximum","ratio_of_ratios")],"OCR")
    return {"linked":linked,"maximum":maximum,"relative":linked/maximum,"cellular_content":ratio("content")}
if __name__=="__main__":
    check()
    out={"scope":"Saved observations and diagnostic summaries only. No scientific status changed.",
         "max_graph_difference":graph(),"paired":paired_results(),"held_and_grid":contrasts(),
         "checks":diagnostics(),"reported_means":empirical()}
    print(json.dumps(out,indent=2,allow_nan=False))
