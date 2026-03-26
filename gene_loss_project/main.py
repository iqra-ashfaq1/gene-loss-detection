"""Gene Loss Detection Pipeline.

Runs BLAST of reference genes against a target genome, parses hits, classifies genes,
and writes a CSV report.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from Bio import SeqIO

# Allow imports from ./src without requiring extra package files.
PROJECT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from gene_loss import Thresholds, classify_genes  # noqa: E402
from parse_blast import parse_blast_tsv  # noqa: E402
from run_blast import BlastNotInstalledError, run_blast  # noqa: E402
from utils import ensure_parent_dir, require_file, setup_logging  # noqa: E402

logger = logging.getLogger(__name__)


def read_gene_ids(query_fasta: Path) -> list[str]:
    """Read gene IDs from a FASTA file."""
    ids: list[str] = []
    with query_fasta.open("r", encoding="utf-8") as handle:
        for rec in SeqIO.parse(handle, "fasta"):
            ids.append(rec.id)
    return ids


def plot_coverage_hist(report_df, out_png: Path) -> None:
    """Save a histogram of coverage values."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cov = report_df["Coverage"].astype(float)

    plt.figure(figsize=(8, 4.5))
    plt.hist(cov, bins=30)
    plt.xlabel("Coverage (align_len / q_len)")
    plt.ylabel("Gene count")
    plt.title("Gene coverage histogram")
    plt.tight_layout()

    ensure_parent_dir(out_png)
    plt.savefig(out_png, dpi=150)
    plt.close()


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Gene Loss Detection Pipeline (BLAST-based)")
    p.add_argument("--query", required=True, help="Reference genes FASTA")
    p.add_argument("--target", required=True, help="Target genome FASTA")
    p.add_argument("--identity", type=float, default=30.0, help="Identity threshold (percent)")
    p.add_argument("--coverage", type=float, default=0.5, help="Coverage threshold (0-1)")
    p.add_argument("--output", default=str(PROJECT_ROOT / "results" / "gene_loss_report.csv"), help="Output CSV path")
    p.add_argument("--top-hits", type=int, default=3, help="Save top N hits per gene to a separate CSV")
    p.add_argument("-v", "--verbose", action="count", default=0, help="Increase logging verbosity")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    setup_logging(args.verbose)

    query_fasta = require_file(args.query, "Query FASTA")
    target_fasta = require_file(args.target, "Target FASTA")
    out_csv = Path(args.output)

    try:
        gene_ids = read_gene_ids(query_fasta)
        if not gene_ids:
            raise ValueError(f"No FASTA records found in query file: {query_fasta}")

        blast_out = out_csv.with_suffix(".blast.tsv")
        run_blast(query_fasta=query_fasta, target_fasta=target_fasta, out_tsv=blast_out)

        hits_df = parse_blast_tsv(blast_out)

        thresholds = Thresholds(identity=args.identity, coverage=args.coverage)
        report_df, top_hits_df = classify_genes(
            gene_ids=gene_ids,
            hits_df=hits_df,
            thresholds=thresholds,
            top_hits_to_save=args.top_hits,
        )

        ensure_parent_dir(out_csv)
        report_df.to_csv(out_csv, index=False)
        logger.info("Wrote report: %s", out_csv)

        if args.top_hits and args.top_hits > 1:
            top_hits_path = out_csv.with_name(out_csv.stem + "_top_hits.csv")
            ensure_parent_dir(top_hits_path)
            top_hits_df.to_csv(top_hits_path, index=False)
            logger.info("Wrote top hits: %s", top_hits_path)

        # Bonus: coverage histogram
        hist_path = out_csv.with_name(out_csv.stem + "_coverage_hist.png")
        plot_coverage_hist(report_df, hist_path)
        logger.info("Saved coverage histogram: %s", hist_path)

    except BlastNotInstalledError as e:
        logger.error(str(e))
        return 2
    except FileNotFoundError as e:
        logger.error(str(e))
        return 2
    except Exception:
        logger.exception("Pipeline failed")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
