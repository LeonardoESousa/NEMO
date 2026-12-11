#!/usr/bin/env python3
"""Detached entry point for NEMO option 2."""

import argparse
import os
from pathlib import Path
import shutil

from nemo import slurm_batch, tools


def run_batch(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch_file")
    parser.add_argument("nproc", type=int)
    parser.add_argument("num", type=int)
    parser.add_argument("--slurm-limit", type=int)
    args = parser.parse_args(argv)
    root = Path.cwd()
    recorded = (root / "Geometries" / slurm_batch.STATE).exists()
    if slurm_batch.enabled(root / args.batch_file):
        if args.slurm_limit is None:
            parser.error("Use option 2 to set the limit for the Slurm watcher.")
        try:
            slurm_batch.run(root, args.batch_file, args.nproc, args.num, args.slurm_limit)
        except (slurm_batch.SlurmBatchError, OSError, ValueError, KeyError) as exc:
            raise SystemExit(f"NEMO Slurm watcher stopped: {exc}") from exc
        return
    if recorded or args.slurm_limit is not None:
        parser.error("A Slurm campaign needs its original tagged batch.sh; no jobs were submitted.")

    for path in root.glob("*.sh"):
        if path.is_file():
            shutil.copy(path, "Geometries")
    os.chdir("Geometries")
    tools.Watcher(".").run(args.batch_file, args.nproc, args.num)
