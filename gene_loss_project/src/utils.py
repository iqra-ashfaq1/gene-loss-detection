"""Shared utilities for the Gene Loss Detection Pipeline."""

from __future__ import annotations

import logging
import sys
from pathlib import Path


def setup_logging(verbosity: int = 0) -> None:
    """Configure root logging.

    Args:
        verbosity: 0=INFO, 1+=DEBUG
    """
    level = logging.DEBUG if verbosity and verbosity > 0 else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def require_file(path: str | Path, label: str) -> Path:
    """Validate a file exists; raise FileNotFoundError with a friendly message."""
    p = Path(path)
    if not p.exists() or not p.is_file():
        raise FileNotFoundError(f"{label} not found: {p}")
    return p


def ensure_parent_dir(file_path: str | Path) -> Path:
    """Create parent directory for a file path, if needed."""
    p = Path(file_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def is_interactive() -> bool:
    """Best-effort check for interactive terminal."""
    return sys.stderr.isatty() and sys.stdout.isatty()
