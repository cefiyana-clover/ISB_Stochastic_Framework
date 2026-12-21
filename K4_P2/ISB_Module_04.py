"""ISB Module 04. Auditable post-processing with strictly separated evidence classes."""
import os
import sys
sys.dont_write_bytecode=True
for env in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[env]="1"
import argparse
from pathlib import Path
import tempfile
import time
from isb02.settings import settings,Vault,ROOT,check,load,digest,encode,sha
from isb04.study import Plan,read,compute
from isb04.report import checker,scientific,finalize,journals,plain
from isb04.controls import run,sample_witness
from isb04.stats import WAIT
from v21.analytics import Engine,same
from v21.checks.analytics import run as math_tests
from v2.figures import design,outcomes
from v2.policy import config as configuration


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config",type=Path)
    g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--self-test",action="store_true")
    g.add_argument("--fixtures",action="store_true")
    g.add_argument("--diagnostics",action="store_true")
    g.add_argument("--analyze",type=Path)
    ap.add_argument("--batches",type=Path)
    ap.add_argument("--output",type=Path)
    ap.add_argument("--engine-config",type=Path)
    ap.add_argument("--backend",choices=("cpu","cuda"))
    g.add_argument("--witness",type=Path)
    g.add_argument("--design",action="store_true")
    g.add_argument("--compare",action="store_true")
    args=ap.parse_args()
    backend=args.backend or configuration(args.engine_config)["analytics"]
    selected="host" if backend=="cpu" else "cuda"
    op=Engine(selected)
    cfg=settings(args.config)
    v=Vault(cfg["vault"])
    plan=Plan(v)
    check(not args.batches or args.diagnostics,"Batch journals require diagnostic mode")
    if args.compare:
        import json
        print(json.dumps(math_tests(selected,True)))
        return
    if args.self_test:
        math_tests(selected,False)
        report=run(False)
        print(encode(plan.coverage()).decode())
        print("[STATUS] Analytic checks and input joins passed. No study decisions issued.")
        return
    dest=(args.output or (cfg["workspace"]/f"report-{time.time_ns()}")).resolve()
    check(not dest.is_relative_to(ROOT) and not dest.is_relative_to(v.root) and not dest.exists(),
          "Use a fresh report directory outside the immutable release")
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        folder=Path(tmp)
        if args.witness:
            from v21.witness import draw
            report=draw(v,op,args.witness,folder)
        elif args.design:
            design(v,op,folder)
            report=dict(scope="INPUT DESIGN ONLY",backend=selected)
        elif args.fixtures:
            check(backend=="cpu","The original fixture renderer is CPU-only. Use --compare for CUDA.")
            report=run(True)
            checker(v,report,folder,cfg["chart_dpi"])
            report["diagnostic_witness"]=sample_witness(v,folder,cfg["chart_dpi"])
        elif args.diagnostics:
            check(backend=="cpu","The V1 diagnostic reader is CPU-only")
            report=journals(v,args.batches or cfg["workspace"]/"batches",folder,cfg["chart_dpi"])
        else:
            data=read(plan,args.analyze)
            # No approved device release exists. The internal release always holds decisions.
            gates={k:dict(grid=0.,controls=False,unstable=True,limited=False) for k in ("P06","P08","P09","PGEN")}
            report=compute(plan,data,gates)
            report["scope"]="INTERNAL PROJECTION ANALYSIS • EXTERNAL GATES PENDING"
            report["input"]=digest(args.analyze/"projection.json")
            for result in report["pcq"].values():
                result["grid"]=None
                check(result["screen"]==WAIT,"No device authority")
            reference=report
            if selected=="cuda":
                import copy
                result=op.compute(plan,data,copy.deepcopy(gates))
                for item in result["pcq"].values():
                    item["grid"]=None
                result.update(scope=reference["scope"],input=reference["input"])
                same(reference,result)
                report=result
            report["backend"]=backend
            outcomes(plan,data,op,folder,report["input"])
            scientific(plan,report,folder,cfg["chart_dpi"])
        report["operations"]={s:digest(ROOT/s) for s in ("v21/analytics.py","v2/analytics.py","v2/figures.py","v21/witness.py")}
        report["coverage"]=plan.coverage()
        report["configuration"]=digest(args.config or ROOT/"config/pipeline.json")
        report["analysis_build"]=sha(encode({f.name:digest(f) for f in sorted((ROOT/"isb04").glob("*.py"))}))
        report["entry"]=digest(Path(__file__))
        report["study_decisions"]={k:WAIT for k in ("P06","P08","P09","PGEN")}
        finalize(folder,report)
        for f,h in load(folder/"receipt.json")["files"].items():
            check(digest(folder/f)==h,"Report readback")
        check(not dest.exists(),"Destination appeared during analysis")
        os.rename(folder,dest)
    print("[REPORT]",report["scope"],dest)
    print("[STATUS] Report files verified. All scientific acceptance decisions remain on hold.")


if __name__=="__main__":
    try:
        main()
    except (ImportError,ValueError,ArithmeticError,OSError,KeyError,RuntimeError) as exc:
        print("[HOLD]",exc,file=sys.stderr)
        sys.exit(2)
