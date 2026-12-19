"""Logging set-up: one logger ("balsel"), console plus a log file per run."""

from __future__ import annotations

import logging
import os
import time

LOGGER_NAME = "balsel"
_FORMAT = "%(asctime)s %(levelname)-7s %(name)s: %(message)s"


def get_logger(name: str | None = None) -> logging.Logger:
    """Return the "balsel" logger or one of its children.

    Args:
        name: child name, e.g. "depth" for "balsel.depth"; None or "" for the "balsel" logger itself.
    """
    return logging.getLogger(LOGGER_NAME if not name else f"{LOGGER_NAME}.{name}")


def setup_logging(log_dir: str | None = None, level: int = logging.INFO) -> str | None:
    """Configure the "balsel" logger: messages go to the console and, with ``log_dir``, to a new log file.

    Args:
        log_dir: folder for the log file ``balsel_<date>_<time>.log``; None writes no file.
        level: logging level, e.g. ``logging.INFO`` or ``logging.DEBUG``.

    Returns:
        The path of the log file, or None without ``log_dir``.
    """
    logger = logging.getLogger(LOGGER_NAME)
    logger.setLevel(level)
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()
    fmt = logging.Formatter(_FORMAT, datefmt="%Y-%m-%d %H:%M:%S")
    console = logging.StreamHandler()
    console.setFormatter(fmt)
    logger.addHandler(console)
    logger.propagate = False
    log_file = None
    if log_dir:
        os.makedirs(log_dir, exist_ok=True)
        log_file = os.path.join(log_dir, f"balsel_{time.strftime('%Y%m%d_%H%M%S')}.log")
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    return log_file
