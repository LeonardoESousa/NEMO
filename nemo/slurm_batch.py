"""Restart-safe Slurm backend for the ensemble runner (option 2 only)."""

from contextlib import contextmanager
import getpass
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile
import time
from uuid import uuid4

STATE = ".nemo-slurm"
MARKER = "# NEMO_BACKEND=slurm"
ACTIVE = {
    "PENDING", "RUNNING", "CONFIGURING", "COMPLETING", "SUSPENDED",
    "RESIZING", "REQUEUED", "SIGNALING", "STAGE_OUT", "STOPPED",
}
TRANSIENT = (subprocess.CalledProcessError, subprocess.TimeoutExpired)


class SlurmBatchError(RuntimeError):
    """The job identity cannot be established safely."""


def enabled(batch_file):
    return any(line.strip() == MARKER for line in Path(batch_file).read_text().splitlines())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_atomic(path, text):
    # A receipt must survive a login reboot. Flush both data and the rename.
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, delete=False
    ) as stream:
        tmp = Path(stream.name)
        try:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def write_json(path, obj):
    write_atomic(path, json.dumps(obj, indent=2, sort_keys=True) + "\n")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


@contextmanager
def ensemble_lock(path):
    import fcntl  # Slurm backend only; leave legacy non-Slurm imports portable.

    with path.open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise SlurmBatchError("A Slurm watcher is already active for this ensemble.") from exc
        yield


def run_command(args, directory):
    return subprocess.run(
        args, cwd=directory, check=True, capture_output=True, text=True, timeout=30
    ).stdout.strip()


def active_jobs(directory):
    data = run_command(
        ["squeue", "-h", "-r", "-u", getpass.getuser(), "-o", "%i|%Z"], directory
    )
    active = set()
    for row in data.splitlines():
        job, sep, workdir = row.partition("|")
        job, workdir = job.strip(), workdir.strip()
        if not sep or not job or not workdir.startswith("/"):
            raise SlurmBatchError(f"Unrecognized Slurm queue record: {row!r}")
        if Path(workdir).resolve() == directory:
            active.add(job)
    return active


def accounting(directory, jobs):
    if not jobs:
        return {}
    data = run_command(
        ["sacct", "-nX", "-P", "-j", ",".join(sorted(jobs)),
         "--format=JobIDRaw,State,ExitCode,WorkDir"],
        directory,
    )
    status = {}
    for row in data.splitlines():
        fields = row.split("|")
        if len(fields) != 4:
            raise SlurmBatchError(f"Unrecognized Slurm accounting record: {row!r}")
        job, state, exitcode, workdir = (piece.strip() for piece in fields)
        if job not in jobs:
            continue
        if not state or not workdir or Path(workdir).resolve() != directory or job in status:
            raise SlurmBatchError(f"Missing, mismatched, or ambiguous WorkDir for Slurm job {job}.")
        status[job] = (state.split()[0].rstrip("+"), exitcode)
    return status


def accepted_job_id(output):
    match = re.fullmatch(r"(?:Submitted batch job )?([0-9]+)", output.strip())
    if not match:
        raise SlurmBatchError("Ambiguous sbatch response; submission was not retried.")
    return match[1]


def geometry_inputs(directory):
    return {
        p.name: digest(p) for p in sorted(directory.glob("*.com"))
        if "Geometr" in p.name and p.is_file()
    }


def log_complete(path):
    log = path.with_suffix(".log")
    if not log.is_file():
        return False
    expected = 1 + path.read_text(encoding="utf-8").count("@@@")
    completed = 0
    with log.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if "fatal error" in line.lower() or "q-chem error" in line.lower():
                return False
            if "Have a nice day" in line:
                completed += 1
    return completed == expected


def setup_campaign(root, directory, journal, batch_file, threads, group_size):
    plan = journal / "campaign.json"
    files = geometry_inputs(directory)
    if not files:
        raise SlurmBatchError("No Geometries/*.com inputs found.")
    if plan.exists():
        saved = read_json(plan)
        if (
            saved["schema"] != 1 or saved["directory"] != str(directory)
            or (saved["batch_file"], saved["threads"], saved["group_size"])
            != (batch_file, threads, group_size)
            or saved["inputs"] != files
            or any(digest(directory / p) != h or digest(root / p) != h
                   for p, h in saved["helpers"].items())
        ):
            raise SlurmBatchError("Ensemble inputs or batch settings changed. Restore the original campaign.")
        return saved

    if list(journal.glob("batch-*.json")):
        raise SlurmBatchError("Slurm records exist without a campaign. Do not start a new run.")
    if active_jobs(directory):
        raise SlurmBatchError("Untracked Slurm jobs are active in Geometries. Wait until they finish.")
    done = []
    for name in files:
        path = directory / name
        if log_complete(path):
            done.append(name)
        elif path.with_suffix(".log").exists():
            raise SlurmBatchError(
                f"Untracked incomplete log {path.with_suffix('.log').name}; "
                "verify no job is active and archive it before a new run."
            )
    helpers = {p.name: digest(p) for p in sorted(root.glob("*.sh")) if p.is_file()}
    if batch_file not in helpers:
        raise SlurmBatchError(f"Missing batch wrapper {batch_file}.")
    for name in helpers:
        # Legacy queued jobs may have used these files. Never overwrite a
        # different copy even after the Slurm queue check above.
        target = directory / name
        if target.exists():
            if digest(target) != helpers[name]:
                raise SlurmBatchError(f"Batch helper {target.name} already exists with different contents.")
        else:
            shutil.copyfile(root / name, target)
    saved = {
        "schema": 1, "directory": str(directory), "batch_file": batch_file,
        "threads": threads, "group_size": group_size, "inputs": files,
        "helpers": helpers, "initially_complete": done,
    }
    write_json(plan, saved)
    return saved


def read_batches(directory, journal, campaign):
    records = {}
    seen = set(campaign["initially_complete"])
    jobs = set()
    for path in sorted(journal.glob("batch-*.json")):
        record = read_json(path)
        script = path.with_suffix(".sh")
        job = record["job"]
        if job is None:
            raise SlurmBatchError(
                f"Unconfirmed submission {path.name}. Check Slurm; NEMO will not guess or resubmit."
            )
        if (
            not re.fullmatch(r"[0-9]+", job) or job in jobs
            or record["outcome"] not in (None, "done", "failed")
            or digest(script) != record["script_sha"]
            or not record["inputs"]
        ):
            raise SlurmBatchError(f"Invalid Slurm receipt: {path.name}.")
        jobs.add(job)
        for name, fingerprint in record["inputs"].items():
            if name in seen or campaign["inputs"].get(name) != fingerprint:
                raise SlurmBatchError(f"Conflicting geometry receipt: {name}.")
            seen.add(name)
        records[path] = record
    return records, seen


def submit(directory, journal, campaign, names):
    paths = [directory / name for name in names]
    inputs = {path.name: digest(path) for path in paths}
    if any(campaign["inputs"][name] != value for name, value in inputs.items()):
        raise SlurmBatchError("An input changed before submission.")
    if any(path.with_suffix(".log").exists() for path in paths):
        raise SlurmBatchError("A new job would overwrite a geometry log. Nothing was submitted.")

    stem = journal / f"batch-{uuid4().hex}"
    script = stem.with_suffix(".sh")
    commands = ["#!/bin/bash", "pids=()"]
    nproc = campaign["threads"] * campaign["group_size"] // len(names)
    for path in paths:
        name, log = (shlex.quote(p.name) for p in (path, path.with_suffix(".log")))
        commands.extend([f"qchem -nt {nproc} {name} {log} &", 'pids+=("$!")'])
        if path != paths[-1]:
            commands.append("sleep 5")
    commands.extend([
        "status=0", 'for pid in "${pids[@]}"; do wait "$pid" || status=1; done', 'exit "$status"',
    ])
    write_atomic(script, "\n".join(commands) + "\n")

    receipt = stem.with_suffix(".json")
    record = {"inputs": inputs, "script_sha": digest(script), "job": None, "outcome": None}
    write_json(receipt, record)
    try:
        response = run_command(["bash", campaign["batch_file"], str(script)], directory)
        record["job"] = accepted_job_id(response)
    except (subprocess.SubprocessError, OSError) as exc:
        # A transport error can follow successful submission. Keep the intent
        # on disk, never reissue this call, and let an operator resolve it.
        raise SlurmBatchError(f"Could not confirm submission {receipt.name}; do not resubmit.") from exc
    write_json(receipt, record)
    print(f"Submitted Slurm job {record['job']}: {', '.join(names)}", flush=True)


def check_status(directory, records):
    active = active_jobs(directory)
    tracked = {r["job"] for r in records.values() if r["outcome"] is None}
    if active - tracked:
        raise SlurmBatchError(f"Untracked active Slurm jobs in Geometries: {sorted(active - tracked)}.")
    terminal = accounting(directory, tracked - active)
    for path, record in records.items():
        result = terminal.get(record["job"])
        if result is None or result[0] in ACTIVE:
            continue
        complete = result == ("COMPLETED", "0:0") and all(
            log_complete(directory / name) for name in record["inputs"]
        )
        record["outcome"] = "done" if complete else "failed"
        write_json(path, record)
        if not complete:
            print(f"Slurm job {record['job']} not fully successful; logs kept, not retried.", flush=True)
    unknown = tracked - active - set(terminal)
    return sum(r["outcome"] is None for r in records.values()), unknown


def read_limit(path):
    """Read the current positive batch cap; invalid edits pause submissions."""
    try:
        value = path.read_text(encoding="utf-8").strip()
        if not re.fullmatch(r"[0-9]+", value) or int(value) < 1:
            raise ValueError("expected a positive integer")
        return int(value)
    except FileNotFoundError:
        # Removing the sentinel is option 4: never cancel accepted jobs.
        return None
    except (OSError, ValueError):
        print("Invalid or unreadable limit.lx; pausing new submissions until corrected.", flush=True)
        return None


def run(root, batch_file, threads, group_size, limit, poll=30):
    """Reattach by recorded receipt; only submit unregistered geometries."""
    root = Path(root).resolve()
    directory = (root / "Geometries").resolve(strict=True)
    if threads < 1 or group_size < 1 or limit < 1:
        raise SlurmBatchError("Slurm batch sizes, thread count, and limit must be positive.")
    journal = directory / STATE
    journal.mkdir(exist_ok=True)
    limit_path = root / "limit.lx"
    with ensemble_lock(journal / "watcher.lock"):
        write_atomic(limit_path, f"{limit}\n")
        while limit_path.is_file():
            try:
                campaign = setup_campaign(root, directory, journal, batch_file, threads, group_size)
                records, _ = read_batches(directory, journal, campaign)
                check_status(directory, records)
                break
            except TRANSIENT:
                print("Slurm status unavailable; pausing without submitting.", flush=True)
                time.sleep(poll)
        else:
            return
        if records:
            print(f"Resuming using {len(records)} recorded Slurm batch(es).", flush=True)
        while limit_path.is_file():
            try:
                records, seen = read_batches(directory, journal, campaign)
                running, unknown = check_status(directory, records)
            except TRANSIENT:
                print("Slurm status unavailable; pausing without submitting.", flush=True)
                time.sleep(poll)
                continue
            waiting = [name for name in campaign["inputs"] if name not in seen]
            if not waiting and not running:
                failed = sum(record["outcome"] == "failed" for record in records.values())
                print(f"Slurm ensemble ended with {failed} failed batch(es).", flush=True)
                return
            # Re-read the live cap (and stop sentinel) before every submission.
            # A lower cap drains naturally; accepted jobs are never cancelled.
            while waiting and not unknown:
                live_limit = read_limit(limit_path)
                if live_limit is None or running >= live_limit:
                    break
                names, waiting = waiting[:group_size], waiting[group_size:]
                submit(directory, journal, campaign, names)
                running += 1
            if unknown:
                print(f"Awaiting Slurm accounting for {', '.join(sorted(unknown))}; no submission.", flush=True)
            time.sleep(poll)
