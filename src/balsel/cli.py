"""Command line: ``balsel run``, ``balsel steps``, ``balsel check-config``."""

from __future__ import annotations

import argparse
import os
import sys

from . import __version__
from .config import ConfigError, dump_config, load_config
from .log import get_logger, setup_logging

HASH_SEED = "0"


def _ensure_hash_seed(argv: list[str]) -> None:
    """Restart the program with PYTHONHASHSEED=0 if it is not set.

    The order of some set() operations (inherited from the thesis code) feeds the random assembly draws, so a
    fixed hash seed is needed for reproducible results. Does nothing when the seed is already 0 or when
    BALSEL_NO_REEXEC is set.

    Args:
        argv: the command line arguments after the program name, passed on to the restarted program.
    """
    if os.environ.get("PYTHONHASHSEED") == HASH_SEED or os.environ.get("BALSEL_NO_REEXEC"):
        return
    env = dict(os.environ, PYTHONHASHSEED=HASH_SEED)
    os.execve(sys.executable, [sys.executable, "-m", "balsel", *argv], env)


def build_parser() -> argparse.ArgumentParser:
    """Build the command line parser with the subcommands ``run``, ``steps`` and ``check-config``.

    Returns:
        The argparse parser.
    """
    parser = argparse.ArgumentParser(
        prog="balsel",
        description="Candidate regions under long-term "
        "balancing selection from assemblies aligned to a reference.",
    )
    parser.add_argument("--version", action="version", version=f"balsel {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="run the pipeline (resumes from finished steps)")
    run.add_argument("-c", "--config", required=True, help="YAML run configuration")
    run.add_argument("--from-step", help="rerun from this step (earlier steps must be done)")
    run.add_argument("--to-step", help="stop after this step")
    run.add_argument("--force", action="store_true", help="rerun every step")
    run.add_argument("--dry-run", action="store_true", help="only show which steps would run")
    run.add_argument("-v", "--verbose", action="store_true", help="debug logging")

    sub.add_parser("steps", help="list the steps")

    chk = sub.add_parser("check-config", help="validate a configuration and print the full settings")
    chk.add_argument("-c", "--config", required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point of the ``balsel`` command.

    Args:
        argv: command line arguments after the program name; None takes them from ``sys.argv``.

    Returns:
        The exit status: 0 on success, 1 when the pipeline failed, 2 for a configuration error.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(argv)

    if args.command == "steps":
        from .pipeline import STEPS

        for i, step in enumerate(STEPS, 1):
            print(f"{i:2d}. {step.name:20s} {step.description}")
        return 0

    try:
        cfg = load_config(args.config)
    except (ConfigError, OSError) as err:
        print(f"balsel: configuration error: {err}", file=sys.stderr)
        return 2

    if args.command == "check-config":
        import yaml

        print(yaml.safe_dump(cfg, sort_keys=False))
        return 0

    _ensure_hash_seed(argv)
    import logging

    from .paths import Paths
    from .pipeline import run_pipeline

    paths = Paths.from_config(cfg)
    log_file = setup_logging(
        None if args.dry_run else paths.log_dir, logging.DEBUG if args.verbose else logging.INFO
    )
    log = get_logger()
    if log_file:
        log.info("Log file: %s", log_file)
        dump_config(cfg, os.path.join(paths.state_dir, "config_used.yml"))
    try:
        report = run_pipeline(cfg, args.from_step, args.to_step, args.force, args.dry_run)
    except Exception:
        log.exception("balsel failed")
        return 1
    for name, status in report:
        log.info("%-20s %s", name, status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
