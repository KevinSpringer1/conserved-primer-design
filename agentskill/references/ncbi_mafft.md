# NCBI + MAFFT Viral Genome Preparation

Use this reference when preparing MSA input before `prepare-phylo` or Agent API submission.

## Principles

- Prefer accession lists from curated literature or NCBI Virus over broad text searches.
- Record the exact query, accession list, date, and NCBI manifest.
- Do not silently drop abnormal sequences. Write a QC report and only drop records using explicit thresholds/reasons.
- MAFFT produces the alignment; the helper only normalizes IDs, checks quality, and performs conservative sequence cleanup.

## MAFFT Installation

Check whether MAFFT is installed:

```bash
python agentskill/scripts/ncbi_mafft.py install-mafft
```

This prints an install plan. To execute the detected install command:

```bash
python agentskill/scripts/ncbi_mafft.py install-mafft --execute
```

Supported installers are Homebrew, mamba, conda, and apt. The helper never installs unless `--execute` is passed.

## NCBI Download

Download by accession:

```bash
python agentskill/scripts/ncbi_mafft.py download-ncbi \
  --accession NC_000000 \
  --accession OR000000 \
  --output ncbi_raw.fasta \
  --manifest ncbi_manifest.json
```

Download by query:

```bash
python agentskill/scripts/ncbi_mafft.py download-ncbi \
  --query '"Target virus"[Organism] AND "complete genome"[Title]' \
  --max-records 100 \
  --email "$NCBI_EMAIL" \
  --api-key "$NCBI_API_KEY" \
  --output ncbi_raw.fasta \
  --manifest ncbi_manifest.json
```

Set `NCBI_EMAIL` and optionally `NCBI_API_KEY` in the environment when available.

## MAFFT Pipeline

Run the full local pipeline from an existing FASTA:

```bash
python agentskill/scripts/ncbi_mafft.py pipeline \
  --input ncbi_raw.fasta \
  --out-dir mafft_ready \
  --thread 4 \
  --adjust-direction \
  --reference-id NC_000000 \
  --drop-reason empty_after_removing_gaps \
  --drop-reason high_n_fraction
```

Run the full local pipeline directly from NCBI:

```bash
python agentskill/scripts/ncbi_mafft.py pipeline \
  --query '"Target virus"[Organism] AND "complete genome"[Title]' \
  --max-records 50 \
  --out-dir mafft_ready \
  --thread 4
```

Key outputs:

- `raw.fasta`: downloaded or copied input FASTA
- `raw.normalized.fasta`: normalized sequence IDs and cleaned DNA alphabet
- `aligned.mafft.fasta`: direct MAFFT output
- `aligned.repaired.fasta`: final alignment after conservative repair/drop rules
- `final_alignment_report.json`: alignment QC report
- `pipeline_summary.json`: all paths, commands, and QC metadata

## Quality Checks

The helper checks:

- All aligned sequences have equal length.
- Unsupported bases are replaced with `N` and reported.
- Per-sequence gap fraction.
- Per-sequence `N` fraction.
- Ungapped length compared with the median.
- Optional p-distance from a reference sequence.

Useful thresholds:

```bash
--max-gap-fraction 0.5
--max-n-fraction 0.25
--min-ungapped-length-ratio 0.8
--max-distance-from-reference 0.35
```

Use `--fail-on-abnormal` only when a pipeline should stop on QC warnings.

## Repair Policy

Conservative automatic repairs:

- Normalize FASTA IDs to Newick-safe IDs.
- Uppercase sequence letters.
- Convert `U` to `T`.
- Replace unsupported characters with `N`.
- Preserve an ID mapping report.

Dropping sequences requires explicit flags:

```bash
--drop-abnormal
```

or targeted reasons:

```bash
--drop-reason empty_after_removing_gaps
--drop-reason high_n_fraction
--drop-reason high_gap_fraction
--drop-reason short_ungapped_length
--drop-reason far_from_reference
```

After repair, inspect `final_alignment_report.json` before using the alignment for `prepare-phylo`.
