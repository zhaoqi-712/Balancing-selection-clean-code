"""Run external programs with logging."""
from __future__ import annotations

import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

from .log import get_logger

log = get_logger("tools")


class ToolError(RuntimeError):
    pass


def require(*programs: str) -> None:
    missing = [p for p in programs if shutil.which(p) is None]
    if missing:
        raise ToolError(f"program(s) not found on PATH: {', '.join(missing)}")


def run(cmd, stdout_path: str | None = None, check: bool = True, cwd: str | None = None,
        shell: bool = False, capture_stderr: bool = False) -> subprocess.CompletedProcess:
    """Run a command. With ``stdout_path`` the standard output is written to that file."""
    text = cmd if isinstance(cmd, str) else " ".join(str(c) for c in cmd)
    log.debug("run: %s", text)
    stderr = subprocess.PIPE if capture_stderr else None
    if stdout_path:
        with open(stdout_path, "w") as out:
            return subprocess.run(cmd, stdout=out, stderr=stderr, check=check, cwd=cwd, shell=shell)
    return subprocess.run(cmd, stderr=stderr, check=check, cwd=cwd, shell=shell)


# --- speed-up (phase 4) ----------------------------------------------------------------------------------

def cpu_count(threads=None) -> int:
    """Number of parallel processes: ``threads`` if set, else SLURM_CPUS_PER_TASK, else all CPUs."""
    if threads:
        return max(1, int(threads))
    slurm = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm and slurm.isdigit():
        return max(1, int(slurm))
    return max(1, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1))


def parallel_map(func, items, workers: int) -> list:
    """``[func(x) for x in items]`` with up to ``workers`` threads (the work is done by external programs).
    Results keep the order of ``items``; the first exception is raised after all started tasks end."""
    items = list(items)
    if workers <= 1 or len(items) <= 1:
        return [func(x) for x in items]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(func, items))
