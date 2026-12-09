#!/usr/bin/env python3
"""Condor-owned ROOT execution; stage, validate, then replace the requested file.
No application runtime timeout or RSS cutoff is imposed.
"""
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import uuid

active = None

def interrupted(signum, _frame):
    raise KeyboardInterrupt

for signum in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
    signal.signal(signum, interrupted)

def group_exists(group):
    try:
        os.killpg(group, 0)
        return True
    except ProcessLookupError:
        return False

def root(expression):
    global active
    active = subprocess.Popen(["root", "-l", "-b", "-q", expression], start_new_session=True)
    print("ROOT_PROCESS_GROUP", active.pid, flush=True)
    try:
        code = active.wait()
    finally:
        # Grace periods below apply only to termination/cleanup, not job runtime.
        old = {sig: signal.signal(sig, signal.SIG_IGN)
               for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP)}
        try:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                if not group_exists(active.pid): break
                os.killpg(active.pid, sig)
                deadline = time.monotonic() + 3
                while group_exists(active.pid) and time.monotonic() < deadline:
                    active.poll()
                    time.sleep(.05)
            active.wait()
            if group_exists(active.pid):
                raise RuntimeError("Cleanup verification failed for exact ROOT process group " + str(active.pid))
            print("ROOT_CLEANUP_VERIFIED", active.pid, flush=True)
        finally:
            for sig, handler in old.items(): signal.signal(sig, handler)
    if code:
        raise RuntimeError("ROOT failed with exit code " + str(code))

args = sys.argv[1:]
if len(args) != 7:
    sys.exit("Expected bins, input, output, DCA, weight, solver, chunk")
bins, source, output, dca, weight, solver, chunk = args
if int(bins) < 10 or int(chunk) < 1 or not math.isfinite(float(dca)) or float(dca) < 0:
    sys.exit("Invalid numeric QA options")
if weight not in ("true", "false") or solver not in ("helix", "line"):
    sys.exit("Invalid weighting/solver option")
final = Path(output).resolve()
final.parent.mkdir(parents=True, exist_ok=True)
stage = final.with_name("." + final.stem + ".staging_" + uuid.uuid4().hex + ".root")
try:
    expression = "prepare_cpm_voxel_qa.C+(" + json.dumps(source) + "," + json.dumps(str(stage))
    expression += "," + repr(float(dca)) + "," + weight + "," + json.dumps(solver)
    expression += "," + chunk + ",-1,{.05,.1,.2,.3,.5},{},0," + bins + ",10,true)"
    root(expression)
    root("CheckCPMGeometryTree.C(" + json.dumps(str(stage)) + ")")
    os.replace(stage, final)
    print("PUBLISHED", final, "bytes=" + str(final.stat().st_size), flush=True)
except BaseException:
    if stage.exists(): stage.unlink()
    raise
