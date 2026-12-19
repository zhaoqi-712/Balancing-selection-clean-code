"""Run external programs with logging."""

from __future__ import annotations

import shutil
import subprocess

from .log import get_logger

log = get_logger("tools")


class ToolError(RuntimeError):
    """An external program needed by a step is not installed."""


def require(*programs: str) -> None:
    """Stop with ToolError when one of the programs is not on PATH.

    Args:
        programs: program names, e.g. "minimap2", "samtools".
    """
    missing = [p for p in programs if shutil.which(p) is None]
    if missing:
        raise ToolError(f"program(s) not found on PATH: {', '.join(missing)}")


def run(
    cmd,
    stdout_path: str | None = None,
    check: bool = True,
    cwd: str | None = None,
    shell: bool = False,
    capture_stderr: bool = False,
) -> subprocess.CompletedProcess:
    """Run an external command and log it.

    Args:
        cmd: the command, as a list of arguments or (with ``shell``) as one string.
        stdout_path: file that receives the standard output; None leaves it on the console.
        check: raise ``subprocess.CalledProcessError`` when the command fails.
        cwd: working directory of the command; None for the current one.
        shell: run ``cmd`` through the shell.
        capture_stderr: keep the standard error in the result instead of printing it.

    Returns:
        The finished process (``subprocess.CompletedProcess``).
    """
    text = cmd if isinstance(cmd, str) else " ".join(str(c) for c in cmd)
    log.debug("run: %s", text)
    stderr = subprocess.PIPE if capture_stderr else None
    if stdout_path:
        with open(stdout_path, "w") as out:
            return subprocess.run(cmd, stdout=out, stderr=stderr, check=check, cwd=cwd, shell=shell)
    return subprocess.run(cmd, stderr=stderr, check=check, cwd=cwd, shell=shell)
