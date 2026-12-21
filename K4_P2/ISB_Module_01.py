#!/usr/bin/env python3
"""ISB Module 01 — Scientific Data Foundation & Experiment Configuration, Track B V1.0.

Run this entry point from the complete release directory using a CPU-only environment.
Only scientific inputs are prepared. No simulation, network or payment code is present.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import sys
import time

sys.dont_write_bytecode = True
PROJECT = Path(__file__).resolve().parent
CODE_LOCK = "95a8e2cc6f182f951af35623f5ebf63fccbfe8b2a1f8d42d2a34d54624c637c9"


def verify_distribution():
    """Reject a drifted module before importing its internal scientific libraries."""
    manifest = (PROJECT / "config/runtime.sha256").read_bytes()
    if hashlib.sha256(manifest).hexdigest() != CODE_LOCK:
        raise ValueError("Runtime inventory differs from release")
    expected = set()
    for row in manifest.decode().splitlines():
        digest, name = row.split("  ", 1)
        file = PROJECT / name
        if file.is_symlink() or hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError("Runtime dependency altered: " + name)
        expected.add(name)
    modules = {f.relative_to(PROJECT).as_posix() for f in (PROJECT / "isb01").glob("*.py")}
    if modules != {name for name in expected if name.startswith("isb01/")}:
        raise ValueError("Unregistered scientific module")


def main():
    start = time.perf_counter()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=PROJECT / "config/owner.json")
    parser.add_argument("--input-root", type=Path, help="Override the read-only parent directory.")
    parser.add_argument("--output", type=Path, help="Override the private vault destination.")
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--verify-only", action="store_true", help="Check both parents and a complete vault.")
    flags.add_argument("--clean-rebuild", action="store_true", help="Rebuild independently and compare. Never replace.")
    flags.add_argument("--resume", action="store_true", help="Reuse a verified completion or recover a stage (default).")
    args = parser.parse_args()
    os.umask(0o077)
    print("[SYSTEM] Initializing the ISB Track B Scientific Data Foundation.", flush=True)
    verify_distribution()
    from isb01.util import owner, say
    from isb01.operations import run
    from isb01.vault import EXPECTED
    cfg = owner(args.config, args.input_root, args.output)
    summary = run(cfg, verify=args.verify_only, rebuild=args.clean_rebuild)
    out = cfg["output"]
    result = dict(root=EXPECTED, master=summary["master"], tasks=summary["tasks"],
                  planned_fixed_steps=summary["planned_steps"], grid_steps=summary["frozen_grid_steps"],
                  adaptive=summary["adaptive_tasks"], elapsed_seconds=round(time.perf_counter()-start, 4),
                  peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  bytes=sum(p.stat().st_size for p in out.rglob("*") if p.is_file()), cloud_USD=0)
    say("METRICS", json.dumps(result, sort_keys=True))
    say("STATUS", "Module 01 input qualification completed within the declared scope.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[FAIL] {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        raise SystemExit(2) from exc
