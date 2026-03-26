"""BLAST execution utilities.

Runs `blastn` via subprocess and ensures a BLAST database exists for the target genome.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

from Bio import SeqIO

from utils import ensure_parent_dir

logger = logging.getLogger(__name__)


BLAST_OUTFMT = "6 qseqid sseqid pident length qlen slen evalue bitscore"


class BlastNotInstalledError(RuntimeError):
    """Raised when NCBI BLAST+ executables are not available on PATH."""


def _which_or_raise(exe: str) -> str:
    found = shutil.which(exe)
    if not found:
        raise BlastNotInstalledError(
            "NCBI BLAST+ is required but was not found on PATH. "
            "Install BLAST+ and ensure `blastn` and `makeblastdb` are available."
        )
    return found


def blast_db_exists(db_prefix: Path) -> bool:
    """Return True if a nucleotide BLAST db for prefix likely exists."""
    # Common files created by makeblastdb for nucl databases.
    # Note: the `-out` prefix can itself include a suffix (e.g., ".fasta"),
    # in which case the DB files are typically "<prefix>.nin" rather than
    # replacing the suffix.
    expected = [Path(str(db_prefix) + ext) for ext in (".nin", ".nsq", ".nhr")]
    return all(p.exists() for p in expected)


def make_blast_db(target_fasta: Path, db_prefix: Path | None = None) -> Path:
    """Create a BLAST nucleotide database from a target genome FASTA.

    Args:
        target_fasta: FASTA used as database input.
        db_prefix: Optional output prefix for database files.

    Returns:
        The database prefix path.
    """
    _which_or_raise("makeblastdb")

    if db_prefix is None:
        # Keep DB alongside the FASTA; use a clean prefix without the FASTA extension.
        # Some BLAST setups can be finicky about dots in db names.
        db_prefix = target_fasta.with_suffix("")

    if blast_db_exists(db_prefix):
        logger.debug("BLAST database exists: %s", db_prefix)
        return db_prefix

    logger.info("Creating BLAST database with makeblastdb: %s", target_fasta)
    cmd = [
        "makeblastdb",
        "-in",
        str(target_fasta),
        "-dbtype",
        "nucl",
        "-out",
        str(db_prefix),
    ]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    if proc.stdout:
        logger.debug("makeblastdb stdout: %s", proc.stdout.strip())
    if proc.stderr:
        logger.warning("makeblastdb stderr: %s", proc.stderr.strip())
    return db_prefix


def run_blast(query_fasta: Path, target_fasta: Path, out_tsv: Path) -> Path:
    """Run blastn for query genes against a target genome.

    Args:
        query_fasta: FASTA of reference genes.
        target_fasta: FASTA of target genome.
        out_tsv: Output TSV path.

    Returns:
        Path to the written BLAST TSV file.
    """
    _which_or_raise("blastn")

    ensure_parent_dir(out_tsv)

    db_prefix = make_blast_db(target_fasta)

    # Auto-select task for short queries (BLAST recommends blastn-short for < ~50bp).
    min_query_len: int | None = None
    with query_fasta.open("r", encoding="utf-8") as handle:
        for rec in SeqIO.parse(handle, "fasta"):
            seq_len = len(rec.seq)
            min_query_len = seq_len if min_query_len is None else min(min_query_len, seq_len)

    task = "blastn-short" if (min_query_len is not None and min_query_len < 50) else "blastn"
    logger.info("Using BLAST task: %s (min query length: %s)", task, min_query_len)

    logger.info("Running BLAST: %s vs %s", query_fasta, target_fasta)
    cmd = [
        "blastn",
        "-task",
        task,
        "-query",
        str(query_fasta),
        "-db",
        str(db_prefix),
        "-out",
        str(out_tsv),
        "-outfmt",
        BLAST_OUTFMT,
    ]

    # blastn writes results to file; capture stderr so failures and warnings are visible.
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if proc.returncode != 0:
        msg = proc.stderr.strip() or "blastn failed with non-zero exit code"
        raise RuntimeError(msg)

    if proc.stderr:
        logger.warning("blastn stderr: %s", proc.stderr.strip())

    return out_tsv
