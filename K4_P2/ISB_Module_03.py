"""ISB Module 03 • persistent scientific execution and bounded qualification."""
import os,sys
sys.dont_write_bytecode=True
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import argparse,json
from isb02.settings import check,atomic,ROOT,load,encode
from v2.policy import config,open_vault,quote
from v21.controller import require_dispatch
from v21.native import Build
from v21.controller import summary
from v2.checks import fixtures
from v21.checks import parity,controller
from v21.perf import benchmark

def main():
    if sys.argv[1:]==["verify"]:
        from v21.verify import verify
        print(json.dumps(verify()))
        return
    # Frozen V1 invocations retain their own explicit, diagnostic-only interface.
    legacy=(("--config" in sys.argv and sys.argv.index("--config")+1<len(sys.argv) and
             load(Path(sys.argv[sys.argv.index("--config")+1])).get("format")=="ISB-Track-B/1")
            or "--diagnostic" in sys.argv or "--retrieve" in sys.argv)
    if legacy:
        import runpy
        runpy.run_path(str(ROOT/"baseline/ISB_Module_03.py"),run_name="__main__")
        return
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--config",type=Path)
    mode=a.add_mutually_exclusive_group(required=True)
    for name in ("dry-run","cost","build","qualify","benchmark","production","resume","assemble","remote"):
        mode.add_argument("--"+name,action="store_true")
    a.add_argument("--device",choices=("host","cuda"),default="cuda")
    a.add_argument("--output",type=Path)
    a.add_argument("--review",type=Path)
    a.add_argument("--source",type=Path)
    a.add_argument("--rate",type=float)
    a.add_argument("--extra",type=float,default=0.)
    a.add_argument("--tax",type=float,default=0.)
    a.add_argument("--guard",type=float,default=1.)
    a.add_argument("--spent",type=float,default=0.)
    a.add_argument("--pending",type=float,default=0.)
    a.add_argument("--analytics-leases",type=int,default=1)
    a.add_argument("--sizes",type=int,nargs="+",default=[64,256,512])
    a.add_argument("--slabs",type=int,default=256)
    a.add_argument("--windows",type=int,default=5)
    mode.add_argument("--forecast",type=Path)
    mode.add_argument("--fiscal",action="store_true")
    a.add_argument("--request",type=Path)
    a.add_argument("--egress-gib",type=float,default=55)
    a.add_argument("--storage-gib",type=float,default=55)
    a.add_argument("--days",type=float,default=3)
    a.add_argument("--screens",type=int,default=2)
    mode.add_argument("--witness",action="store_true")
    mode.add_argument("--grid-review",type=Path)
    mode.add_argument("--poll",type=Path)
    mode.add_argument("--cancel",type=Path)
    mode.add_argument("--settle",type=Path)
    o=a.parse_args()
    c=config(o.config)
    if (o.build or o.qualify or o.benchmark or o.witness) and o.device=="cuda":
        from v21.runtime import gpu_check
        gpu_check("T4")
    if o.output:
        check(not o.output.resolve().is_relative_to(ROOT) and not o.output.exists(),"Require a new external output")
    v=open_vault()
    if o.forecast:
        from v21.fiscal import forecast
        result=forecast(load(o.forecast),v,c)
    elif o.fiscal:
        from v21.fiscal import planning
        result=planning(v,c)
    elif o.settle:
        from v21.cloud import settle
        check(o.review,"Signed settlement required")
        result=settle(load(o.settle),load(o.review))
    elif o.poll or o.cancel:
        from v21.cloud import owner_action
        result=owner_action("poll" if o.poll else "cancel",load(o.poll or o.cancel))
    elif o.witness:
        from v21.witness import capture
        check(o.output and o.output.suffix==".json","Specify a new .json output for the witness")
        result=capture(v,c,o.device,o.output)
    elif o.grid_review:
        from v21.grids import screen
        check(o.review,"Reviewed phase identity required")
        result=screen(v,o.grid_review,load(o.review)["qualification"])
    elif o.dry_run:
        result=summary(v,c)
    elif o.cost:
        result=quote(v,c,o.rate,o.analytics_leases,o.extra,o.tax,o.spent,o.pending,o.guard,o.egress_gib,o.storage_gib,o.days,o.screens)
    elif o.build:
        b=Build(o.device)
        result=dict(device=b.backend,hardware=b.hardware,compiler=b.version,log=b.compile_log,
                    identity=b.identity,binary=b.binary_sha256,abi=b.sizes,qualified=False)
    elif o.qualify:
        b=Build(o.device)
        result=dict(parity=parity.run(b,v,False,c["block"],c["graph"]),controls=fixtures.fixtures(v,b),
                    journal=controller.run(o.device,c),status="INTERNAL SCREENS ONLY")
    elif o.benchmark:
        check(o.device=="cuda","The benchmark requires CUDA")
        result=benchmark(v,c,o.sizes,o.windows,o.slabs)
    elif o.assemble:
        from v21.assembly import assemble
        check(o.source and o.review and o.output,"Provide a verified run, phase identities and new output")
        print(encode(assemble(v,o.source,o.output,load(o.review))).decode())
        return
    elif o.remote or o.production or o.resume:
        if not o.request:
            require_dispatch()
        from v21.cloud import dispatch
        result=dispatch(load(o.request),c)
    else:
        require_dispatch()
    if o.output:
        atomic(o.output,encode(result))
    print(json.dumps(result,allow_nan=False,sort_keys=True))

if __name__=="__main__":
    try:
        main()
    except (OSError,ImportError,ArithmeticError,RuntimeError,ValueError,KeyError) as exc:
        print("[HOLD]",exc,file=sys.stderr)
        sys.exit(2)
