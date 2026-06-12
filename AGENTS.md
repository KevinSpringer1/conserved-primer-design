# Agent Instructions

This repository is a client-side agent skill package for the VirusPrimerPro website API.

## Primary Goal

Help users run conserved primer, primer-site, PhyloGuide, and tNGS panel workflows through the VirusPrimerPro Agent API. Do not use or assume access to the VirusPrimerPro GUI unless the user explicitly asks for browser interaction.

## Required Behavior

- Read `agentskill/SKILL.md` before calling the API.
- Use `agentskill/scripts/vpp_agent_api.py` for key requests, uploads, polling, results, artifacts, and downloads.
- Use `agentskill/scripts/ncbi_mafft.py` for NCBI download, FASTA repair, MAFFT execution, and alignment QC.
- Use `agentskill/scripts/curate_references.py` before assigning genotype/subtype/clade groups.
- Use `agentskill/scripts/primer_panel_qc.py` before wet-lab delivery.
- Use polling for long jobs. Do not keep a single HTTP request open while computation runs.
- Never print, log, commit, or hard-code full API keys.

## Environment

Expected variables:

```bash
VPP_AGENT_BASE_URL="https://your-virusprimerpro-host.example"
VPP_AGENT_API_KEY="vpp_live_<prefix>_<secret>"
VPP_AGENT_ADMIN_TOKEN="<admin-token-only-when-needed>"
```

## Production Gate

Before reporting a design as ready, verify:

- taxonomy/group definitions are citation-backed;
- accession manifests are filtered and reproducible;
- alignments passed QC;
- primer wet-lab QC passed;
- off-target specificity was screened;
- panel coverage and pool interactions were reviewed;
- validation report was generated.
