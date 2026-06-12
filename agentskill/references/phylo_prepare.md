# PhyloGuide Preparation

Use this guide before calling `submit --mode phylo_guide`.

## Required Inputs

- An aligned FASTA MSA. All sequences must have equal length.
- A genotype/background grouping file based on curated evidence.
- A reference sequence ID present in the MSA, or an already aligned single-record reference FASTA.

The helper produces:

- `aligned.normalized.fasta`: FASTA headers normalized for Newick and annotation matching
- `tree.newick`: neighbor-joining tree from pairwise genetic distances
- `annotation.json`: PhyloGuide annotation consumed by the service
- `id_mapping.json`: original ID to normalized ID mapping
- `distance_matrix.json`: full pairwise p-distance matrix
- `reference_distances.json`: genetic distances from the reference sequence
- `prepare_phylo_report.json`: provenance and validation report

## Literature Workflow

If the user asks for species-specific genotype groups, first identify the species. If the species is missing or ambiguous, ask for it.

When a species is known:

1. Search recent and canonical literature for genotype/subtype/clade nomenclature.
2. Prefer primary papers, ICTV/taxonomy references, and curated public-health references over unsourced web pages.
3. Extract the group names, diagnostic reference accessions if available, and any distance thresholds or clade definitions.
4. Record citations in `prepare-phylo --citation` and summarize selection rationale in `--literature-note`.
5. Create `groups.json` from the user-provided or downloaded sequence IDs. Do not assign a sequence to a genotype only because an LLM infers it from a name.

## groups.json Schema

Preferred form:

```json
{
  "species": "Target species name",
  "target_group": "GenotypeA",
  "references": [
    {
      "title": "Paper or taxonomy source",
      "doi": "10.xxxx/example",
      "pmid": "12345678",
      "note": "Defines genotype names used here"
    }
  ],
  "groups": [
    {
      "name": "GenotypeA",
      "kind": "genotype",
      "seq_ids": ["seqA", "seqB"]
    },
    {
      "name": "Background",
      "kind": "background",
      "seq_ids": ["seqC"]
    }
  ]
}
```

Simple mapping form is also accepted:

```json
{
  "GenotypeA": ["seqA", "seqB"],
  "Background": ["seqC"]
}
```

## Command

```bash
python agentskill/scripts/vpp_agent_api.py prepare-phylo \
  --msa aligned.fasta \
  --groups-file groups.json \
  --species "Target species name" \
  --reference-id seqA \
  --target-group GenotypeA \
  --citation "Author Year DOI/PMID or URL" \
  --literature-note "Genotype names follow the cited classification." \
  --out-dir phylo_ready
```

For smoke tests only, `--allow-ungrouped` creates one group named `All`.

## Validation Rules

- Sequence IDs are normalized to Newick-safe IDs. Always inspect `id_mapping.json`.
- All MSA records must be assigned to a group unless `--allow-unassigned` is explicitly passed.
- `--reference-fasta` must already be aligned to the same length as the MSA.
- Pairwise distances use p-distance over comparable A/C/G/T sites. Gaps, Ns, and ambiguous bases are ignored per pair.
- The tree is a deterministic neighbor-joining tree built from the genetic distance matrix.
