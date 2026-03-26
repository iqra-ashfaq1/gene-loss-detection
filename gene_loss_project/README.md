# Gene Loss Detection Pipeline

A reproducible, BLAST-based Python pipeline to identify candidate gene loss events by comparing reference genes against a target genome.

The pipeline:
1. Takes a FASTA file of reference genes
2. Compares them against a target genome (FASTA) using **NCBI BLAST+ (blastn)**
3. Parses tabular BLAST results
4. Classifies each gene as **Present** or **Possibly Lost**
5. Outputs a clean CSV report

## Project Structure

```
gene_loss_project/
│── data/
│   ├── ref_genes.fasta
│   ├── target_genome.fasta
│── results/
│── src/
│   ├── run_blast.py
│   ├── parse_blast.py
│   ├── gene_loss.py
│   ├── utils.py
│── main.py
│── requirements.txt
│── README.md
```

## Requirements

- Python 3.10+
- NCBI BLAST+ installed and available on your `PATH` (must include `blastn` and `makeblastdb`)

Python dependencies are listed in `requirements.txt`:
- pandas
- biopython
- matplotlib
- tqdm

## Installation

```bash
cd gene_loss_project
python -m venv .venv
# Windows
.venv\Scripts\activate
pip install -r requirements.txt
```

## Installing BLAST+

### Option A: conda (recommended)

```bash
conda install -c bioconda blast
```

### Option B: NCBI installers

Download BLAST+ for your OS from the NCBI BLAST+ downloads page and ensure the installation directory is added to your `PATH`.

You can verify installation by running:

```bash
blastn -version
makeblastdb -version
```

## Running the Pipeline

Example command (from inside `gene_loss_project/`):

```bash
python main.py --query data/ref_genes.fasta --target data/target_genome.fasta
```

Common options:
- `--identity` : percent identity threshold (default: 30)
- `--coverage` : query coverage threshold (default: 0.5)
- `--output`   : output report path (default: `results/gene_loss_report.csv`)
- `--top-hits` : also save top N hits per gene to `*_top_hits.csv` (default: 3)

## Thresholds (How classification works)

For each gene, the pipeline selects the best hit by **highest bitscore**.

Classification logic:
- If `(pident >= identity_threshold) AND (coverage >= coverage_threshold)` → **Present**
- Otherwise → **Possibly Lost**

Where:
- `pident` is BLAST percent identity
- `coverage = align_len / q_len`

A confidence score is also computed:

`confidence_score = (0.6 * coverage) + (0.4 * (pident / 100))`

## Outputs

Main CSV report columns:

- `Gene`
- `Status`
- `Identity`
- `Coverage`
- `Bitscore`
- `ConfidenceScore`

Additional outputs:
- `results/gene_loss_report_coverage_hist.png`: histogram of coverage values (bonus)
- `results/gene_loss_report_top_hits.csv`: top-N hits per gene (bonus)

## Sample Output

Example (illustrative):

| Gene | Status | Identity | Coverage | Bitscore | ConfidenceScore |
|------|--------|----------|----------|----------|-----------------|
| geneA_ref | Present | 98.1 | 0.95 | 210.4 | 0.962 |
| geneC_ref | Possibly Lost | 0.0 | 0.0 | 0.0 | 0.0 |

## Notes

- The pipeline automatically creates a BLAST database for the target FASTA if it does not already exist.
- If BLAST+ is missing, the pipeline exits with an error and a helpful message.
