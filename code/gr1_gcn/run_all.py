"""Durable sequential runner for the two architectures/tasks described in GR1."""
from pathlib import Path
import json
import os
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_gcn"
STATUS = OUT / "job_status.json"


def save(state):
    temporary = STATUS.with_suffix(".tmp")
    temporary.write_text(json.dumps(state, indent=2))
    temporary.replace(STATUS)


def run():
    state = dict(status="running", runner_pid=os.getpid(), started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                 architecture="GR1 two-layer GCN", epochs=200, threads=2, phases=[])
    save(state)
    for task in ["classification", "regression"]:
        logfile = OUT / (task+"_training.log")
        command = [sys.executable, "-u", str(ROOT/"code/gr1_gcn/train.py"), "--task", task, "--epochs", "200", "--threads", "2"]
        with logfile.open("a") as log:
            process = subprocess.Popen(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
            state["active_task"], state["child_pid"] = task, process.pid
            save(state)
            code = process.wait()
        state["phases"].append(dict(task=task, returncode=code, log=str(logfile)))
        # Report writing does not inspect or choose models by test performance.
        subprocess.run([sys.executable, str(ROOT/"code/gr1_gcn/summarize.py")], cwd=ROOT, check=True)
        if code:
            state["status"] = "failed"
            state["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
            save(state)
            return code
        save(state)
    state["status"] = "completed"
    state["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    state.pop("child_pid", None)
    save(state)
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
