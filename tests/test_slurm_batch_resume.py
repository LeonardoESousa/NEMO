"""Simulated login reboots: these tests never touch live Slurm."""

import json
from pathlib import Path
import subprocess

import pytest

from nemo import batch, slurm_batch, tools


class Reboot(Exception):
    pass


class FakeSlurm:
    def __init__(self):
        self.queue = {}
        self.finished = {}
        self.submissions = []
        self.timeouts = 0
        self.unknown_jobs = set()
        self.response = None

    def call(self, args, directory):
        if args[0] == "squeue":
            if self.timeouts:
                self.timeouts -= 1
                raise subprocess.TimeoutExpired(args, 30)
            return "\n".join(f"{job}|{folder}" for job, folder in self.queue.items())
        if args[0] == "sacct":
            requested = set(args[args.index("-j") + 1].split(","))
            return "\n".join(
                f"{job}|{state}|{exitcode}|{folder}"
                for job, (state, exitcode, folder) in self.finished.items()
                if job in requested and job not in self.unknown_jobs
            )
        assert args[0:2] == ["bash", "batch.sh"]
        script = Path(args[2])
        content = script.read_bytes()
        job = str(1000 + len(self.submissions))
        self.submissions.append((job, script, content))
        self.queue[job] = directory
        return self.response if self.response is not None else job

    def finish(self, job, *, state="COMPLETED", exitcode="0:0", workdir=None):
        directory = self.queue.pop(job)
        self.finished[job] = (state, exitcode, workdir or directory)


@pytest.fixture
def ensemble(tmp_path, monkeypatch):
    geometry = tmp_path / "Geometries"
    geometry.mkdir()
    for i in range(1, 4):
        (geometry / f"Geometry-{i}-.com").write_text("Q-Chem input\n@@@\nsecond leg\n")
    batch_file = tmp_path / "batch.sh"
    batch_file.write_text("#!/bin/bash\n# NEMO_BACKEND=slurm\nexec sbatch --parsable nemo.sh \"$1\"\n")
    fake = FakeSlurm()
    monkeypatch.setattr(slurm_batch, "run_command", fake.call)
    monkeypatch.chdir(tmp_path)
    return geometry, fake


def restart(num=1, limit=1):
    return batch.run_batch(["batch.sh", "8", str(num), "--slurm-limit", str(limit)])


def reboot(_):
    raise Reboot("simulated login node restart")


def normal(geometry, i, endings=2):
    (geometry / f"Geometry-{i}-.log").write_text("Have a nice day\n" * endings)


def read_receipts(geometry):
    return [
        json.loads(p.read_text())
        for p in (geometry / slurm_batch.STATE).glob("batch-*.json")
    ]


def test_option_two_dispatches_detached_managed_runner(ensemble, monkeypatch):
    settings = iter(["2", "8", "1"])
    monkeypatch.setattr("builtins.input", lambda _: next(settings))
    calls = []
    monkeypatch.setattr(tools, "Popen", lambda command, **kwargs: calls.append((command, kwargs)))
    tools.batch()
    command, kwargs = calls[0]
    assert command == ["nemo_batch_run", "batch.sh", "8", "1", "--slurm-limit", "2"]
    assert kwargs["start_new_session"] is True
    assert (Path.cwd() / "nemo-slurm.log").is_file()
    assert not (Path.cwd() / "limit.lx").exists()


def test_grouped_batch_rejoins_and_only_submits_remaining_geometry(ensemble, monkeypatch):
    geometry, fake = ensemble
    monkeypatch.setattr(slurm_batch.time, "sleep", reboot)
    with pytest.raises(Reboot):
        restart(num=2)
    job, script, content = fake.submissions[0]
    assert b"qchem -nt 8 Geometry-1-.com" in content
    assert b"qchem -nt 8 Geometry-2-.com" in content

    def tick(_):
        if job in fake.queue:
            assert len(fake.submissions) == 1
            normal(geometry, 1)
            normal(geometry, 2)
            fake.finish(job)
        else:
            assert len(fake.submissions) == 2
            normal(geometry, 3)
            fake.finish("1001")

    monkeypatch.setattr(slurm_batch.time, "sleep", tick)
    restart(num=2)
    assert script.read_bytes() == content
    assert len({path for _, path, _ in fake.submissions}) == 2
    assert b"qchem -nt 16 Geometry-3-.com" in fake.submissions[1][2]
    items = read_receipts(geometry)
    assert {item["job"] for item in items} == {"1000", "1001"}
    assert all(item["outcome"] == "done" for item in items)


def test_scheduler_timeout_and_missing_accounting_both_hold_submissions(ensemble, monkeypatch):
    geometry, fake = ensemble
    monkeypatch.setattr(slurm_batch.time, "sleep", reboot)
    with pytest.raises(Reboot):
        restart()
    fake.finish("1000")
    fake.unknown_jobs.add("1000")
    fake.timeouts = 1
    normal(geometry, 1)
    ticks = []

    def step(_):
        ticks.append(1)
        if len(ticks) <= 2:
            assert len(fake.submissions) == 1
        if len(ticks) == 2:
            fake.unknown_jobs.clear()
        if len(ticks) >= 3:
            j = len(ticks) - 1
            assert len(fake.submissions) == j
            normal(geometry, j)
            fake.finish(str(999 + j))

    monkeypatch.setattr(slurm_batch.time, "sleep", step)
    restart()
    assert len(fake.submissions) == 3


def test_ambiguous_submission_keeps_intent_and_never_resubmits(ensemble):
    geometry, fake = ensemble
    fake.response = "No recognized job id"
    with pytest.raises(SystemExit, match="Ambiguous sbatch"):
        restart()
    assert len(fake.submissions) == 1
    assert read_receipts(geometry)[0]["job"] is None
    fake.queue.clear()  # Even an empty queue cannot resolve a lost receipt.
    with pytest.raises(SystemExit, match="Unconfirmed submission"):
        restart()
    assert len(fake.submissions) == 1


def test_legacy_jobs_never_adopted_from_workdir_alone(ensemble):
    geometry, fake = ensemble
    fake.queue["999"] = geometry
    with pytest.raises(SystemExit, match="Untracked Slurm jobs"):
        restart()
    assert fake.submissions == []
    assert (geometry / "Geometry-1-.com").is_file()


def test_cannot_replay_with_a_changed_input(ensemble, monkeypatch):
    geometry, fake = ensemble
    monkeypatch.setattr(slurm_batch.time, "sleep", reboot)
    with pytest.raises(Reboot):
        restart()
    (geometry / "Geometry-1-.com").write_text("different input\n")
    with pytest.raises(SystemExit, match="inputs or batch settings changed"):
        restart()
    assert len(fake.submissions) == 1


def test_completion_requires_exact_workdir(ensemble, monkeypatch, tmp_path):
    geometry, fake = ensemble
    monkeypatch.setattr(slurm_batch.time, "sleep", reboot)
    with pytest.raises(Reboot):
        restart()
    fake.finish("1000", workdir=tmp_path)
    normal(geometry, 1)
    with pytest.raises(SystemExit, match="mismatched.*WorkDir"):
        restart()
    assert len(fake.submissions) == 1


def test_incomplete_managed_log_preserved_and_no_resubmit(ensemble, monkeypatch):
    geometry, fake = ensemble
    monkeypatch.setattr(slurm_batch.time, "sleep", reboot)
    with pytest.raises(Reboot):
        restart()
    normal(geometry, 1, endings=1)
    fake.finish("1000")
    with pytest.raises(Reboot):
        restart()
    failed = [r for r in read_receipts(geometry) if r["job"] == "1000"][0]
    assert failed["outcome"] == "failed"
    assert (geometry / "Geometry-1-.log").read_text() == "Have a nice day\n"
    assert b"Geometry-1-.com" not in fake.submissions[1][2]


def test_lock_and_option_four_leave_existing_job_untouched(ensemble, monkeypatch):
    geometry, fake = ensemble
    journal = geometry / slurm_batch.STATE
    journal.mkdir()
    with slurm_batch.ensemble_lock(journal / "watcher.lock"):
        with pytest.raises(SystemExit, match="watcher is already active"):
            restart()
    monkeypatch.setattr(slurm_batch.time, "sleep", lambda _: Path("limit.lx").unlink())
    restart()
    assert list(fake.queue) == ["1000"]
    assert len(fake.submissions) == 1


def test_untagged_batch_still_uses_legacy_runner(ensemble, monkeypatch):
    geometry, fake = ensemble
    Path("batch.sh").write_text("#!/bin/bash\nexec ts bash \"$1\"\n")
    invoked = []
    monkeypatch.setattr(tools.Watcher, "run", lambda self, *args: invoked.append(args))
    batch.run_batch(["batch.sh", "8", "1"])
    assert invoked == [("batch.sh", 8, 1)]
    assert Path.cwd() == geometry
    assert fake.submissions == []


def test_live_limit_increase_replenishes_without_restart(ensemble, monkeypatch):
    geometry, fake = ensemble
    ticks = []

    def step(_):
        ticks.append(1)
        if len(ticks) == 1:
            assert len(fake.submissions) == 1
            Path("limit.lx").write_text("3\n")
        else:
            assert len(fake.submissions) == 3
            for i in range(1, 4):
                normal(geometry, i)
                fake.finish(str(999 + i))

    monkeypatch.setattr(slurm_batch.time, "sleep", step)
    restart(limit=1)
    assert all(r["outcome"] == "done" for r in read_receipts(geometry))


def test_live_limit_decrease_waits_without_cancelling(ensemble, monkeypatch):
    geometry, fake = ensemble
    ticks = []

    def step(_):
        ticks.append(1)
        if len(ticks) == 1:
            assert list(fake.queue) == ["1000", "1001"]
            Path("limit.lx").write_text("1")
            normal(geometry, 1)
            fake.finish("1000")
        elif len(ticks) == 2:
            assert list(fake.queue) == ["1001"]
            assert len(fake.submissions) == 2
            normal(geometry, 2)
            fake.finish("1001")
        else:
            assert list(fake.queue) == ["1002"]
            normal(geometry, 3)
            fake.finish("1002")

    monkeypatch.setattr(slurm_batch.time, "sleep", step)
    restart(limit=2)
    assert all(r["outcome"] == "done" for r in read_receipts(geometry))


@pytest.mark.parametrize("invalid", ["", "0", "-1", "2.5", "oops", "1 2"])
def test_invalid_live_limit_pauses_then_recovers(ensemble, monkeypatch, invalid):
    geometry, fake = ensemble
    ticks = []

    def step(_):
        ticks.append(1)
        if len(ticks) == 1:
            assert len(fake.submissions) == 1
            Path("limit.lx").write_text(invalid)
            normal(geometry, 1)
            fake.finish("1000")
        elif len(ticks) == 2:
            assert len(fake.submissions) == 1
            assert not fake.queue
            assert read_receipts(geometry)[0]["outcome"] == "done"
            Path("limit.lx").write_text("2")
        else:
            assert len(fake.submissions) == 3
            for i in (2, 3):
                normal(geometry, i)
                fake.finish(str(999 + i))

    monkeypatch.setattr(slurm_batch.time, "sleep", step)
    restart(limit=1)
    assert all(r["outcome"] == "done" for r in read_receipts(geometry))


def test_live_limit_rechecked_between_submissions(ensemble, monkeypatch):
    geometry, fake = ensemble

    def change_cap_after_first_submission(args, directory):
        result = fake.call(args, directory)
        if args[:2] == ["bash", "batch.sh"] and len(fake.submissions) == 1:
            Path("limit.lx").write_text("1")
        return result

    def step(_):
        assert len(fake.submissions) == 1
        Path("limit.lx").unlink()

    monkeypatch.setattr(slurm_batch, "run_command", change_cap_after_first_submission)
    monkeypatch.setattr(slurm_batch.time, "sleep", step)
    restart(limit=3)
    assert list(fake.queue) == ["1000"]
