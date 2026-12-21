#!/usr/bin/env python3
"""ISB Module 02. CPU diagnostic reference and scientific controls."""
import os
import sys
import argparse
from pathlib import Path
sys.dont_write_bytecode=True
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
from isb02.settings import settings,Vault,indices,check,digest,load,ROOT
from isb02.qualification import qualify,diagnostic_controls
from isb02.engine import Context,Reference


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config",type=Path)
    parser.add_argument("--parents",type=Path,default=Path("/kaggle/input"))
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--self-test",action="store_true")
    group.add_argument("--qualify",action="store_true")
    args=parser.parse_args()
    cfg=settings(args.config)
    v=Vault(cfg["vault"])
    if args.qualify:
        report=qualify(v,args.parents,cfg["workspace"]/"reference")
        print("[REFERENCE] Golden archive",report["gold"])
    else:
        from isb02.qualification import verify_gold
        report=verify_gold(v,ROOT/"evidence/reference")
        diagnostic_controls(v)
    print("[STATUS] CPU reference checks passed in the declared diagnostic scope.")


if __name__=="__main__":
    main()
