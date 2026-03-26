"""Gene loss classification.

Classifies reference genes as Present vs Possibly Lost based on best BLAST hit.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Iterable

import pandas as pd
from tqdm import tqdm

from utils import is_interactive

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class Thresholds:
    identity: float = 30.0
    coverage: float = 0.5


def confidence_score(coverage: float, pident: float) -> float:
    """Compute confidence score as (0.6 * coverage) + (0.4 * (pident / 100))."""
    return (0.6 * coverage) + (0.4 * (pident / 100.0))


def select_top_hits(hits_df: pd.DataFrame, top_n: int = 1) -> pd.DataFrame:
    """Select top N hits per gene by bitscore (desc), then evalue (asc)."""
    if hits_df.empty:
        return hits_df.copy()

    top_n = max(1, int(top_n))
    ordered = hits_df.sort_values(by=["gene", "bitscore", "evalue"], ascending=[True, False, True])
    return ordered.groupby("gene", as_index=False, sort=False).head(top_n).reset_index(drop=True)


def classify_genes(
    gene_ids: Iterable[str],
    hits_df: pd.DataFrame,
    thresholds: Thresholds = Thresholds(),
    top_hits_to_save: int = 1,
    show_progress: bool | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Classify genes using best BLAST hit.

    Args:
        gene_ids: All query gene IDs to report (including those with no hits).
        hits_df: Parsed BLAST hits DataFrame.
        thresholds: Identity/coverage thresholds.
        top_hits_to_save: Also return a DataFrame with top-N hits per gene.
        show_progress: Override progress bar display.

    Returns:
        (report_df, top_hits_df)
    """
    gene_ids = list(gene_ids)

    if show_progress is None:
        show_progress = is_interactive()

    top_hits_df = select_top_hits(hits_df, top_n=top_hits_to_save)

    # Best hit for classification
    best_hits = select_top_hits(hits_df, top_n=1)
    best_by_gene = {row["gene"]: row for _, row in best_hits.iterrows()} if not best_hits.empty else {}

    records: list[dict] = []
    lost_count = 0

    iterator = tqdm(gene_ids, desc="Classifying genes", disable=not show_progress)
    for gene_id in iterator:
        row = best_by_gene.get(gene_id)

        if row is None:
            status = "Possibly Lost"
            pident = 0.0
            cov = 0.0
            bitscore = 0.0
        else:
            pident = float(row["pident"])
            cov = float(row["coverage"]) if pd.notna(row.get("coverage")) else float(row["align_len"] / row["q_len"])
            bitscore = float(row["bitscore"])
            if (pident >= thresholds.identity) and (cov >= thresholds.coverage):
                status = "Present"
            else:
                status = "Possibly Lost"

        if status != "Present":
            lost_count += 1

        records.append(
            {
                "Gene": gene_id,
                "Status": status,
                "Identity": round(pident, 3),
                "Coverage": round(cov, 4),
                "Bitscore": round(bitscore, 3),
                "ConfidenceScore": round(confidence_score(cov, pident), 4),
            }
        )

    report_df = pd.DataFrame.from_records(records)

    logger.info("Genes processed: %d", len(gene_ids))
    logger.info("Genes classified as lost: %d", lost_count)

    return report_df, top_hits_df
