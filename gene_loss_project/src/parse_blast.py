"""BLAST output parsing.

Parses tabular BLAST output (outfmt 6) into a pandas DataFrame and computes coverage.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)


COLUMNS = [
    "gene",
    "subject",
    "pident",
    "align_len",
    "q_len",
    "s_len",
    "evalue",
    "bitscore",
]


def empty_blast_df() -> pd.DataFrame:
    """Return an empty BLAST DataFrame with the expected schema."""
    df = pd.DataFrame(columns=COLUMNS)
    # set dtypes where possible
    for col in ("pident", "align_len", "q_len", "s_len", "evalue", "bitscore"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["coverage"] = pd.Series(dtype=float)
    return df


def parse_blast_tsv(blast_tsv: str | Path) -> pd.DataFrame:
    """Parse BLAST outfmt 6 TSV to DataFrame.

    Handles empty files gracefully.

    Returns:
        DataFrame with COLUMNS plus computed `coverage`.
    """
    path = Path(blast_tsv)
    if not path.exists() or path.stat().st_size == 0:
        logger.warning("Empty BLAST output: %s", path)
        return empty_blast_df()

    df = pd.read_csv(path, sep="\t", header=None, names=COLUMNS)

    if df.empty:
        logger.warning("No BLAST hits found in: %s", path)
        return empty_blast_df()

    # Ensure numeric columns
    numeric_cols = ["pident", "align_len", "q_len", "s_len", "evalue", "bitscore"]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # Coverage: aligned length / query length
    df["coverage"] = df["align_len"] / df["q_len"]

    # Drop rows with missing essential fields
    df = df.dropna(subset=["gene", "subject", "pident", "align_len", "q_len", "bitscore"]).reset_index(drop=True)

    return df
