"""Run one CPU arm and publish a comparison when both arms have finished."""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import time

from prepare import prepare
from protocol import DT_PS, STAGES, protocol, steps
from metrics import analyze
from compare import compare

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parents[1] / "cases" / "single_sema"


def save(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def load(path):
    return json.loads(path.read_text())


def field(log, label, default=None):
    result = re.search(r"^\s*" + re.escape(label) + r"\s*(.+)$", log, re.M)
    if not result and default is None:
        raise ValueError(f"Missing {label} in GROMACS log")
    return result.group(1).strip() if result else default


def command(run, args, logname):
    cmd = [str(x) for x in args]
    with (run / "commands.txt").open("a") as history:
        print(shlex.join(cmd), file=history)
    log = run / logname
    with log.open("a") as out:
        result = subprocess.run(cmd, cwd=run, stdout=out, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{cmd[1]} failed in {log}\n" + log.read_text(errors="replace")[-1600:])


def checkpoint_step(run, gmx, stage):
    # dump also writes coordinates. Consume all output, keeping only the scalar step.
    with (run / f"{stage}.checkpoint.log").open("w") as err:
        proc = subprocess.Popen([gmx, "dump", "-cp", stage + ".cpt"], cwd=run,
                                text=True, stdout=subprocess.PIPE, stderr=err)
        with proc, proc.stdout:
            found = [int(m[1]) for line in proc.stdout if (m := re.match(r"^\s*step\s*=\s*(\d+)\s*$", line))]
    if proc.returncode or len(found) != 1:
        raise RuntimeError(f"Could not verify {stage}.cpt")
    return found[0]


def run_stage(run, gmx, stage, threads, deadline):
    # On a clean -maxh pause, retain the segment timing separately. GROMACS
    # truncates its old log back to the last checkpoint when appending.
    progress = run / (stage + ".json")
    record = load(progress) if progress.exists() else {"step": 0, "wall_s": 0, "complete": False}
    if record["complete"]:
        return record
    mdp = run / "input" / (stage + ".mdp")
    target = int(re.search(r"^nsteps\s*=\s*(\d+)", mdp.read_text(), re.M)[1])
    print(f"{stage} starting at step {record['step']} of {target}", flush=True)
    if not record["step"]:
        prev = {"em": "input/begin", "nvt": "em", "npt": "nvt", "production": "npt"}[stage]
        prep = [gmx, "grompp", "-f", mdp, "-c", prev + ".gro", "-p", "input/topol.top",
                "-o", stage + ".tpr", "-po", stage + ".out.mdp"]
        if stage in ("nvt", "npt"):
            prep.extend(["-r", "em.gro"])
        if stage in ("npt", "production"):
            prep.extend(["-t", prev + ".cpt"])
        command(run, prep, stage + ".grompp.log")
    cmd = [gmx, "mdrun", "-deffnm", stage, "-ntmpi", 1, "-ntomp", threads,
           "-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu", "-cpt", 5]
    if record["step"]:
        if checkpoint_step(run, gmx, stage) != record["step"]:
            raise RuntimeError("Checkpoint changed since pause")
        cmd.extend(["-cpi", stage + ".cpt", "-append"])
    if deadline:
        remaining = deadline - time.time() - 300
        if remaining < 120:
            raise TimeoutError(f"Insufficient time left for {stage}")
        if stage != "em":
            cmd.extend(["-maxh", f"{remaining / 3600:.7f}"])
    command(run, cmd, stage + ".mdrun.log")
    log = (run / (stage + ".log")).read_text(errors="replace")
    if "LINCS WARNING" in log or "Fatal error" in log:
        raise RuntimeError(f"Inspect {stage}.log before continuing")
    if stage == "em":
        if "Steepest Descents converged to Fmax" not in log:
            raise RuntimeError("Energy minimization did not converge")
        record["complete"] = True
    else:
        last = checkpoint_step(run, gmx, stage)
        if not record["step"] < last <= target:
            raise RuntimeError(f"Unexpected {stage} step {last}")
        record.update(step=last, complete=(last == target))
        if stage == "production":
            walls = re.findall(r"^\s*Time:\s+[\d.]+\s+([\d.]+)", log, re.M)
            if not walls or float(walls[-1]) <= 0:
                raise RuntimeError("Missing positive Wall t in production.log")
            record["wall_s"] += float(walls[-1])
            hardware = dict(cpu=field(log, "Brand:", "unknown"), gromacs=field(log, "GROMACS version:"),
                            simd=field(log, "SIMD instructions:", "unknown"))
            if record.get("hardware", hardware) != hardware:
                raise RuntimeError("Production hardware changed across restarts")
            record["hardware"] = hardware
    if record["complete"] and not (run / (stage + ".gro")).is_file():
        raise RuntimeError(f"Missing final {stage}.gro")
    save(progress, record)
    if not record["complete"]:
        raise TimeoutError(f"{stage} paused at step {record['step']} / {target}")
    return record


def finish_pair(pair, discard_ps, automatic):
    # Shared scratch, both sbatch tasks may finish simultaneously.
    with (pair / ".pair.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not all((pair / key / "summary.json").exists() and
                   load(pair / key / "status.json")["status"] == "complete" for key in ("aa", "hybrid")):
            if automatic:
                print("Arm complete. Waiting for the other arm to publish its results.")
                return
            raise ValueError("Both arms must have a complete summary.json")
        dest = pair / "comparison"
        if automatic and (dest / "comparison.json").exists():
            return
        report = compare(pair / "aa", pair / "hybrid", dest, discard_ps)
        print(f"Hybrid / AA speedup {report['speedup']:.3f}x")
        print((dest / "comparison.md").read_text(encoding="utf-8"))
        print("Comparison saved in", dest)


def simulate(args, gmx):
    pair, model = args.pair, args.model
    run = pair / model
    print("Results directory:", run, flush=True)
    mdps = protocol(args)
    threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    if threads < 1:
        raise ValueError("Set OMP_NUM_THREADS to the allocated core count")
    settings = dict(threads=threads, production_ns=args.production_ns, nvt_ps=args.nvt_ps,
                    npt_ps=args.npt_ps, stride_ps=args.stride_ps, seed=args.seed, discard_ps=args.discard_ps,
                    dt_ps=DT_PS, temperature_K=298.15, pressure_bar=1, cutoff_nm=1.2,
                    mdp_sha256=hashlib.sha256("".join(mdps.values()).encode()).hexdigest(),
                    code_sha256=hashlib.sha256(b"".join((HERE / f).read_bytes() for f in
                        ("prepare.py", "protocol.py", "run.py", "metrics.py", "compare.py"))).hexdigest())
    pair.mkdir(parents=True, exist_ok=True)
    with (pair / ".pair.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        config = pair / "settings.json"
        if config.exists() and load(config) != settings:
            raise ValueError("Mismatched settings or code for this pair. Use identical options or a new NAME.")
        if args.resume:
            if load(run / "status.json")["status"] != "paused":
                raise ValueError("Only a clean wall-time pause can be resumed")
        else:
            if run.exists():
                raise FileExistsError(f"{run} already exists. Choose a fresh NAME or resume a paused arm.")
            run.mkdir()
            save(config, settings)
        save(run / "status.json", dict(status="running", job_id=os.getenv("SLURM_JOB_ID")))
    analyzing = False
    try:
        if not args.resume:
            (run / "code").mkdir()
            for source in HERE.glob("*.py"):
                shutil.copy2(source, run / "code")
            meta = prepare(model, ASSETS, run / "input")
            save(run / "input/metadata.json", meta)
            for stage, content in mdps.items():
                (run / "input" / (stage + ".mdp")).write_text(content)
        else:
            meta = load(run / "input/metadata.json")
        command(run, [gmx, "--version"], "gromacs-version.txt")
        deadline = int(os.getenv("SLURM_JOB_END_TIME", "0"))
        for stage in STAGES:
            timing = run_stage(run, gmx, stage, threads, deadline)
        wall = timing["wall_s"]
        perf = dict(wall_s=wall, ns_per_day=args.production_ns * 86400 / wall)
        print(f"{model} production {perf['ns_per_day']:.3f} ns/day. Computing structural metrics.")
        analyzing = True
        series = analyze(gmx, run)
        with series.open() as stream:
            times = [float(r["time_ps"]) for r in csv.DictReader(stream)]
        n = steps(args.production_ns * 1000) // steps(args.stride_ps) + 1
        if len(times) != n or any(not math.isclose(t, i * args.stride_ps, rel_tol=2e-7, abs_tol=1e-5)
                                  for i, t in enumerate(times)):
            raise ValueError(f"Expected {n} evenly spaced frames including both production endpoints")
        save(run / "summary.json", dict(model=model, settings=settings, system=meta, performance=perf,
             quality=load(run / "analysis/quality.json"),
             frames=n, hardware=timing["hardware"], node=socket.gethostname(), job_id=os.getenv("SLURM_JOB_ID")))
        save(run / "status.json", dict(status="complete", frames=n))
    except Exception as exc:
        state = "paused" if analyzing or isinstance(exc, TimeoutError) else "failed"
        save(run / "status.json", dict(status=state, reason=str(exc)))
        if state == "paused":
            print("Repeat this arm with --resume and identical settings.")
        raise
    finish_pair(pair, args.discard_ps, automatic=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["aa", "hybrid", "compare"])
    p.add_argument("pair", type=Path)
    p.add_argument("--production-ns", type=float, default=1.0)
    p.add_argument("--nvt-ps", type=float, default=100)
    p.add_argument("--npt-ps", type=float, default=500)
    p.add_argument("--stride-ps", type=float, default=2)
    p.add_argument("--seed", type=int, default=1729)
    p.add_argument("--discard-ps", type=float, default=0)
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    args.pair = args.pair.resolve()
    if args.model == "compare":
        finish_pair(args.pair, args.discard_ps, automatic=False)
    else:
        gmx = shutil.which(os.environ.get("GMX", "gmx"))
        if not gmx:
            p.error("GROMACS not found. Activate the MD environment.")
        simulate(args, str(Path(gmx).absolute()))


if __name__ == "__main__":
    main()
