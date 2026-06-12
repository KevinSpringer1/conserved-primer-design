# Claude Code Instructions

This repository contains only a VirusPrimerPro Agent API skill package. Its purpose is to help Claude Code operate the VirusPrimerPro website API for conserved primer design and tNGS panel workflows.

## Use The Helpers

Prefer the bundled scripts over ad hoc HTTP calls:

- `agentskill/scripts/vpp_agent_api.py`: API key flow, run submission, chunk upload, polling, artifact download.
- `agentskill/scripts/ncbi_mafft.py`: NCBI download, MAFFT, FASTA repair, alignment QC.
- `agentskill/scripts/curate_references.py`: literature-backed taxonomy and accession manifests.
- `agentskill/scripts/specificity_screen.py`: local background FASTA off-target screen.
- `agentskill/scripts/primer_panel_qc.py`: primer QC, panel selection, pool assignment, wet-lab export, validation report.
- `agentskill/scripts/run_orchestrator.py`: batch submission and polling.
- `agentskill/scripts/advanced_phylogeny.py`: external-tree validation and phylogeny tool planning.

## API Rules

- Set credentials through environment variables.
- Submit jobs and poll status every 30 seconds or longer for heavy runs.
- Download artifacts only after `succeeded`.
- On `failed`, report status metadata and available artifacts.
- Do not store secrets in generated files.

## Skill Loading

Use `agentskill/SKILL.md` as the main entry. Load task-specific files under `agentskill/skills/` only when the user asks for that workflow step.
