"""Redraw all manuscript figures and check published projections. No GPU or network needed."""
from pathlib import Path
import argparse, csv, hashlib, io, json, tempfile, zipfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

# K4 P2 / A3. Run as a script next to data/ or paste it in a notebook cell.
# The standalone Colab notebook embeds the inputs and calls this same script.
MANIFESTS = {'0380c5a7ee06f0f90f4da48ab8449f10c42b2f2fd43bfd76568dd489da851ad4', '933161fad3e8c1a0afe61daa6391185f4dedfc4efbabad977cce39ac4c249654'}
def sha(blob):
    return hashlib.sha256(blob).hexdigest()

def workspace():
    root = Path(__file__).resolve().parent if globals().get("__file__") else Path.cwd()
    if (root / "data/source_hashes.csv").is_file():
        return root
    if (Path.cwd() / "data/source_hashes.csv").is_file():
        return Path.cwd()
    try:
        from google.colab import files
    except ImportError as exc:
        raise FileNotFoundError("Keep data/ beside make_figures.py, or use the standalone Colab notebook.") from exc
    print("Unggah ZIP naskah ISB K4 P2. Hanya data tervalidasi yang dibaca.")
    uploaded = files.upload()
    require(len(uploaded) == 1, "Choose exactly one ISB ZIP.")
    target = Path(tempfile.mkdtemp(prefix="isb_input_"))
    (target/"data").mkdir()
    with zipfile.ZipFile(io.BytesIO(next(iter(uploaded.values())))) as z:
        def get(name):
            info = z.getinfo("data/" + name)
            require(info.file_size < 16*1024**2, "Unexpected input size")
            return z.read(info)
        manifest = get("source_hashes.csv")
        require(sha(manifest) in MANIFESTS, "Unknown ISB data manifest")
        for item in csv.DictReader(io.StringIO(manifest.decode("utf-8-sig"))):
            name = item["file"]
            require(Path(name).name == name, "Invalid filename")
            raw = get(name)
            require(sha(raw) == item["sha256"], name)
            (target/"data"/name).write_bytes(raw)
        (target/"data/source_hashes.csv").write_bytes(manifest)
    return target

def rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def require(test, msg):
    if not test:
        raise ValueError(msg)

ROOT = workspace()
DATA = ROOT / "data"
def verify():
    require(sha((DATA/"source_hashes.csv").read_bytes()) in MANIFESTS, "Unrecognized source_hashes.csv")
    for item in rows("source_hashes.csv"):
        file = DATA / item["file"]
        require(hashlib.sha256(file.read_bytes()).hexdigest() == item["sha256"], str(file))
verify()
with np.load(DATA/"paired_50000.npz", allow_pickle=False) as f:
    paired = dict(f)
with np.load(DATA/"design_50000.npz", allow_pickle=False) as f:
    design = dict(f)
report = json.loads((DATA/"results.json").read_text())
ch = report["challenges"]
I, II, ink, grey, line, pale = "#126581","#bb471d","#152e43","#506679","#dae4ea","#f0f6f7"
cmap = LinearSegmentedColormap.from_list("sea",["#f1f7f7","#a7d7d4","#428e99","#10405e"])
plt.rcParams.update({"font.size":8, "axes.titlesize":9,"axes.labelsize":8,
    "xtick.labelsize":7.5,"ytick.labelsize":7.5,"legend.fontsize":7.5,
    "font.family":"DejaVu Sans","text.color":ink,"axes.labelcolor":ink,
    "axes.edgecolor":"#889eac","xtick.color":grey,"ytick.color":grey,
    "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.65,
    "xtick.major.size":2.5,"ytick.major.size":2.5,"pdf.fonttype":42,"ps.fonttype":42,
    "axes.axisbelow":True,"grid.color":line,"grid.linewidth":.55,"legend.frameon":False})
def label(ax, title):
    ax.set_title(title,loc="left",pad=7,fontweight="bold",color=ink)
def show(fig, name):
    fig.savefig(output/(name+".pdf"),metadata={"CreationDate":None,"ModDate":None,
                   "Title":name,"Creator":"ISB manuscript figures"})
    if png:
        fig.savefig(output/(name+".png"),dpi=360)
    plt.close(fig)
    print("Rendered",name)
def table(ax, value, xlabels, ylabels, fmt, vmin, vmax, fs=8):
    require(np.isfinite(value).all() and vmin <= value.min() <= value.max() <= vmax, "Heatmap range")
    require(value.shape == (len(ylabels),len(xlabels)), "Heatmap dimensions")
    ax.imshow(value, aspect="auto", vmin=vmin, vmax=vmax,cmap=cmap,interpolation="none")
    ax.set_xticks(np.arange(len(xlabels)), labels=xlabels)
    ax.set_yticks(np.arange(len(ylabels)), labels=ylabels)
    ax.tick_params(length=0,pad=4)
    for s in ax.spines.values(): s.set_visible(False)
    for (i,j),x in np.ndenumerate(value):
        ax.add_patch(Rectangle((j-.5,i-.5),1,1,fc="none",ec="white",lw=1))
        ax.text(j,i,format(x,fmt),va="center",ha="center",fontsize=fs,
                color="white" if (x-vmin)/(vmax-vmin)>.61 else ink)
def counts(arm):
    return np.bincount(design["stratum"], weights=paired[arm+"_event"],minlength=20).astype(int).reshape(4,5)
def check():
    n=len(paired["pid"])
    require(n==50000 and np.unique(paired["pid"]).size==n and
            np.array_equal(design["pid"],paired["pid"]), "paired identity")
    require(design["axis_names"][:2].tolist()==["B","Omega"], "Axis order")
    b,omega=design["axes"][:,:2].T
    require(((b>=.80)&(b<1.08)&(omega>=1)&(omega<4)).all(), "Cell bounds")
    require(np.array_equal(5*np.digitize(b,[.87,.94,1.01])+np.digitize(omega,[1.6,2.2,2.8,3.4]),
                           design["stratum"]),"strata")
    require(np.all(np.bincount(design["stratum"])==2500),"cell count")
    first,second=(paired[k+"_event"] for k in ("I","II"))
    four=np.bincount(first.astype(int)+2*second.astype(int))
    require(four.tolist()==[44795,113,4015,1077],"cross-tabulation")
    for arm in ("I","II"):
        obs=paired[arm+"_event"]
        c=paired[arm+"_confirm_16_90_ticks"]
        require(np.array_equal((c>=0).any(1),obs),"site membership")
        require(np.array_equal(obs,paired[arm+"_recovery"]) and
                not paired[arm+"_recurrent"].any() and not paired[arm+"_active"].any(),"joint recovery")
        require(np.all((paired[arm+"_restricted"]>=0)&(paired[arm+"_restricted"]<=1)), "Time range")
        times=paired[arm+"_restricted"][obs]
        m=report["master"][arm]
        require(np.allclose([np.sum(times<=t)/n for t in m["normalized_grid"]],m["cdf"],atol=1e-12,rtol=0),"CDF")
        print(arm,"events by stratum",counts(arm).tolist(),"conditional median",np.median(times))
    block,cell=design["block"],design["stratum"]
    require(np.all(np.bincount(cell[block==-1],minlength=20)==452), "IID allocation")
    require(all(np.all(np.bincount(cell[block==j],minlength=20)==128) for j in range(16)), "Digital allocation")
    for r in rows("audit_master.csv"):
        arm,e=r["arm"],r["endpoint"]
        if e not in ("event","Q","restricted"):continue
        def get(a):return paired[a+"_"+e].astype(float)
        x=get(arm) if arm!="II-I" else get("II")-get("I")
        a=np.array([x[block==i].mean() for i in range(16)])
        iid=np.array([x[(cell==i)&(block==-1)] for i in range(20)])
        va=.8192**2*a.var(ddof=1)/16
        vi=.1808**2*iid.var(axis=1,ddof=1)/(20**2*452)
        df=(va+vi.sum())**2/(va**2/15+(vi**2).sum()/451)
        observed=[x.mean(),a.mean(),iid.mean(),np.sqrt(va+vi.sum()),df]
        ref=[float(r[k]) for k in ("mean","digital","iid","se","df")]
        require(np.allclose(observed,ref,rtol=1.e-10,atol=1.e-13),e+" "+arm)
    for r in rows("audit_PCQ.csv"):
        x=np.array([float(t["value"]) for t in rows("audit_PCQ_blocks.csv") if t["metric"]==r["metric"]])
        require(len(x)==8 and abs(x.mean()-float(r["mean"]))<1.e-12,r["metric"])
        require(r["official"].startswith("INCONCLUSIVE"),"status")
    q=paired["II_Q"]-paired["I_Q"]
    require((int((q>0).sum()),int((q<0).sum()),int((q==0).sum()))==(5030,175,44795),"Deficit pairs")
    require(np.array_equal(q==0,(paired["I_Q"]==0)&(paired["II_Q"]==0)), "Nonzero equal deficits")
    print("Q increases, decreases, ties",int(sum(q>0)),int(sum(q<0)),int(sum(q==0)))
    cube=np.asarray(report["marker"]["threshold_cadence"])
    require(cube.shape==(3,5,5,8) and np.allclose(cube[1,2,2],report["marker"]["values"],rtol=0,atol=1e-12),
            "P08 axes: cadence, threshold 16, threshold 90, block")
    t=cube.mean(-1)
    require(abs(t[1,2,2]-np.mean(report["marker"]["values"]))<1e-12,"P08")
    print("P08 range",t.min(),t.max(),"MSE",np.mean(report["marker"]["mse"],axis=1))
    print("Projection checks passed. This does not replay the stochastic solver.")
def fig1():
    fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.58),gridspec_kw={"width_ratios":[1.03,1]})
    fig.subplots_adjust(left=.086,right=.99,top=.85,bottom=.2,wspace=.53)
    root={r["case"]:r for r in rows("roots.csv")}
    turn=float(root["turn"]["A90"])
    zstar=float(root["turn"]["Z"])
    ds=sorted((k[4:] for k in root if k.startswith("high")),key=lambda k:zstar-float(root["high"+k]["Z"]))
    delta=[zstar-float(root["high"+k]["Z"]) for k in ds]
    require(np.allclose(delta,[.00025,.001,.02],atol=1e-12,rtol=0),"Turn offsets")
    require(all(root["high"+k]["Z"]==root["saddle"+k]["Z"] for k in ds),"Paired equilibria")
    offsets=[format(x,".6g") for x in delta]
    for arm,col,mark,lab in [("high",I,"o","High"),("saddle",II,"^","Saddle")]:
        a.scatter(range(1,4),[float(root[arm+d]["A90"]) for d in ds],c=col,s=28,marker=mark,label=lab,zorder=3)
    a.scatter(0,turn,s=31,marker="D",color=ink,zorder=4)
    a.annotate("Turn",(0,turn),xytext=(0,9),textcoords="offset points",ha="center",size=7)
    a.set(ylim=(.85,1.13),xlim=(-.42,3.4),ylabel="Equilibrium ATP at ROI 90 (mM)",xlabel=r"Distance below turn ($Z_* - Z$)")
    a.set_xticks(range(4),["0",*offsets])
    a.legend(loc="lower left",handlelength=1,borderpad=.1,handletextpad=.35)
    a.grid(axis="y")
    names=[s+d for d in ds for s in ("high","saddle")]
    f=ch["fixed_root_controls"]
    nums=np.array([[f[n+"/"+proc]["confirmed"] for proc in "NHPM"] for n in names])
    require((nums[::2].sum(),nums[1::2].sum(),nums[-1].sum())==(6,222,161)
            and len(f)==24 and all(val["n"]==64 for val in f.values()),"FOLD")
    table(b,nums,list("NHPM"),[s+" "+d for d in offsets for s in ("High","Saddle")],"d",0,64)
    b.set_xlabel("Noise condition")
    label(a,"A   Fixed equilibria")
    label(b,"B   Confirmations per 64 paths")
    show(fig,"fig01_fold")
def fig2():
    fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.73),gridspec_kw={"width_ratios":[1,1.16]})
    fig.subplots_adjust(left=.085,right=.984,top=.855,bottom=.19,wspace=.62)
    roi=rows("roi.csv")
    require([int(r["roi"]) for r in roi]==list(range(148)), "ROI indexing")
    require({int(r["roi"]):float(r["w"]) for r in roi if float(r["w"])}=={16:.35,17:.15,90:.35,91:.15},"Weights")
    xy=np.array([[float(t[k]) for k in ("x_mm","y_mm")] for t in roi])
    mat=np.load(DATA/"W.npy", allow_pickle=False)
    require(mat.shape==(148,148) and np.allclose(mat,mat.T) and np.count_nonzero(np.triu(mat,1))==10878,"graph")
    i,j=np.triu_indices(148,1)
    ix=np.argsort(-mat[i,j],kind="stable")[:300]
    a.add_collection(LineCollection(np.stack((xy[i[ix]],xy[j[ix]]),axis=1),colors="#c1d1d9",linewidths=.5))
    a.scatter(*xy.T,color="#7093a8",s=6,linewidths=0)
    for k in [16,17,90,91]:
        x,y=xy[k]
        a.scatter(x,y,color=II if k in (16,90) else I,edgecolor="white",linewidth=.55,s=36,zorder=4)
        a.annotate(str(k),(x,y),xytext=(76*np.sign(x),35 if k in (17,91) else -37),ha="center",
                   color=ink,size=7.5,weight="bold",arrowprops=dict(arrowstyle="-",color=ink,lw=.55))
    a.set(xlim=(-88,88),ylim=(-102,84),aspect="equal",xlabel="x (mm)",ylabel="y (mm)")
    label(a,"A   Cortical centroids")
    m=report["secondary"]["map"]
    full=m["disconnected"]+ch["mapping_contrasts"]["disconnected"]["full_minus_control"][0]
    rebuilt=[v+ch["mapping_contrasts"][k]["full_minus_control"][0] for k,v in m.items()]
    require(len(rebuilt)==6 and np.allclose(rebuilt,full,atol=1e-14,rtol=0),"Matched spatial controls")
    names=["Full","No exchange","Flat maps","Permuted","No repression","Flat, no exchange","Uniform load"]
    val=np.array([full]+[m[t] for t in ("disconnected","flat","permuted","no_mu","load_only","uniform")])
    b.barh(range(7),val*1000,height=.61,color=[II]+[I]*6)
    for k,t in enumerate(val):
        b.text(t*1000+.30,k,f"{t*1000:.4f}" if k in (2,5) else f"{t*1000:.2f}",va="center",size=6.65)
    b.set_yticks(range(7),names)
    b.set(xlim=(0,27.0),ylim=(6.55,-.6),xlabel=r"Mean timing contrast $D_L$ ($\times 10^{-3}$)")
    b.tick_params(axis="y",length=0)
    b.grid(axis="x")
    label(b,"B   Matched spatial controls")
    show(fig,"fig02_spatial")
def fig3():
    fig,a=plt.subplots(figsize=(3.24,2.18))
    fig.subplots_adjust(left=.168,right=.96,bottom=.24,top=.95)
    for k,c,style in (("I",I,"--"),("II",II,"-")):
        x=np.sort(paired[k+"_restricted"][paired[k+"_event"]])
        y=100*np.arange(len(x)+1)/len(paired["pid"])
        require(abs(y[-1]-(2.380 if k=="I" else 10.184))<1e-12,"Event fraction")
        a.step(np.r_[0,x,1],np.r_[y,y[-1]],where="post",lw=1.6,color=c,ls=style)
        a.text(.975,y[-1]+.35,f"{k}   {y[-1]:.3f}%",ha="right",color=c,weight="bold",size=8)
    a.set(xlim=(0,1),ylim=(0,11.85),xlabel=r"Fraction of profile horizon ($t/T$)",ylabel="Confirmed profiles (%)",yticks=range(0,12,2))
    a.grid(axis="y")
    show(fig,"fig03_time")
def fig4():
    fig,axs=plt.subplots(2,1,figsize=(3.24,3.43))
    fig.subplots_adjust(left=.263,right=.99,bottom=.15,top=.918,hspace=.4)
    for a,k in zip(axs,("I","II")):
        table(a,counts(k),["1–1.6","1.6–2.2","2.2–2.8","2.8–3.4","3.4–4"],["0.80–0.87","0.87–0.94","0.94–1.01","1.01–1.08"],"d",0,1600,7.6)
        a.tick_params(axis="x",labelsize=6.25)
        a.set_ylabel(r"Capacity $B$")
        label(a,"Regime "+k)
    axs[0].tick_params(labelbottom=False)
    axs[1].set_xlabel(r"Challenge $\Omega$")
    show(fig,"fig04_cells")
def fig5():
    fig,a=plt.subplots(figsize=(3.24,2.34))
    fig.subplots_adjust(left=.19,right=.99,bottom=.22,top=.86)
    t=np.asarray(report["marker"]["threshold_cadence"])[1].mean(-1)*1e3
    ticks=["0.3","0.4","0.5","0.6","0.7"]
    table(a,t,ticks,ticks,".3f",1.96,2.28,7.3)
    a.add_patch(Rectangle((1.51,1.51),.98,.98,ec=II,fc="none",lw=1.6))
    a.set(xlabel="ATP threshold at ROI 90 (mM)",ylabel="ATP threshold at ROI 16 (mM)")
    label(a,r"Held-out MSE reduction ($\times 10^{-3}$)")
    show(fig,"fig05_thresholds")
def fig6():
    fig,a=plt.subplots(figsize=(3.24,2.86))
    fig.subplots_adjust(left=.18,right=.96,bottom=.185,top=.96)
    x,y=paired["I_Q"],paired["II_Q"]
    require(min(x.min(),y.min())>=0 and max(x.max(),y.max())<=.4, "Deficit outside plot")
    zeros=np.count_nonzero((x==0)&(y==0))
    a.plot([0,.4],[0,.4],lw=.7,color=grey,ls="--")
    for mask,c in ((y>x,II),(x>y,I)):
        a.scatter(x[mask],y[mask],s=2.5,color=c,alpha=.44,linewidths=0,rasterized=False)
    a.set(xlim=(-.009,.405),ylim=(-.009,.405),xticks=np.arange(5)*.1,yticks=np.arange(5)*.1,
          aspect="equal",xlabel=r"Mean deficit $Q$, regime I",ylabel=r"Mean deficit $Q$, regime II")
    a.scatter([0],[0],color=ink,s=16,zorder=4)
    a.annotate(f"{zeros:,} at zero",(0,0),xytext=(.136,.028),size=7.2,
               arrowprops=dict(arrowstyle="-",lw=.55,color=ink))
    a.text(.392,.134,f"{(y>x).sum():,} higher",ha="right",color=II,size=7.4)
    a.text(.392,.102,f"{(y<x).sum():,} lower",ha="right",color=I,size=7.4)
    show(fig,"fig06_burden")
def fig7():
    fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.48),gridspec_kw={"width_ratios":[1.16,1]})
    fig.subplots_adjust(left=.082,right=.962,top=.85,bottom=.22,wspace=.51)
    controls=ch["switch"]
    for i,(case,txt,col,mk) in enumerate(zip(("PostPair","PostG","PostU","PostR3"),
                ("Pair","Gain","Supply","Reference"),(I,"#0c876e",II,grey),("o","^","s","D"))):
        r=controls[case+"/90"]
        for roi in (16,90):
            rec=controls[f"{case}/{roi}"]
            cdf=np.asarray(rec["cdf"])
            require(rec["n"]==rec["prior"]==64 and np.allclose(rec["grid"],np.linspace(0,450,21))
                    and np.all(np.diff(cdf)>=0) and cdf[0]==0 and cdf[-1]==int(case!="PostR3")
                    and 0<=rec["restricted"]<=450, "Switch experiment")
        a.plot(r["grid"],np.array(r["cdf"])*100,marker=mk,ms=3.2,color=col,label=txt,lw=.8,fillstyle="none")
        d=[controls[case+"/"+str(k)]["restricted"] for k in (16,90)]
        b.plot(d,[i-.11,i+.11],color="#95a6b1",lw=.7,zorder=1)
        for j,c in enumerate((I,II)):
            b.scatter(d[j],i-.11+.22*j,s=20,color=c,marker=("o","^")[j],label=("ROI 16","ROI 90")[j] if not i else "",zorder=3)
    a.set(xlim=(-6,456),ylim=(-5,106),xticks=[0,90,180,270,360,450],xlabel="Time since switch (model units)",ylabel="Recovered at ROI 90 (%)")
    a.legend(loc="center right",handlelength=1.5)
    b.set_yticks(range(4),["Pair","Gain","Supply","Reference"])
    b.set(xlim=(0,470),ylim=(3.5,-.5),xlabel="Restricted delay (model units)",xticks=[0,90,180,270,360,450])
    b.legend(loc="upper right",handletextpad=.2)
    a.grid(axis="y")
    b.grid(axis="x")
    label(a,"A   Recovery at reporting times")
    label(b,"B   Mean delay by site")
    show(fig,"fig07_recovery")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--png",action="store_true",help="Also export 360 dpi previews.")
    cli.add_argument("--out",type=Path,default=ROOT/"figures")
    cli.add_argument("--check-only",action="store_true")
    # IPython supplies its own -f argument when a script is pasted into a cell.
    inline = not globals().get("__file__")
    args=cli.parse_args(["--png"] if inline else None)
    check()
    output,png=args.out,args.png
    if not args.check_only:
        output.mkdir(exist_ok=True,parents=True)
        for f in (fig1,fig2,fig3,fig4,fig5,fig6,fig7): f()

        if inline:
            bundle=output.parent/"ISB_Figures.zip"
            with zipfile.ZipFile(bundle,"w",zipfile.ZIP_DEFLATED) as z:
                for item in sorted(output.glob("fig0[1-7]_*")):
                    if item.suffix in (".pdf",".png"):
                        z.write(item,"figures/"+item.name)
            print(bundle)
            try:
                from google.colab import files
            except ImportError:
                pass
            else:
                files.download(str(bundle))
