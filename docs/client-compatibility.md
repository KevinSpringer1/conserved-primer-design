# Client Compatibility

This package is designed to be usable by multiple coding-agent clients while keeping the VirusPrimerPro API workflow consistent.

## Codex

Codex-compatible entry:

```text
agentskill/SKILL.md
```

Use the main skill for API work and the smaller skills under `agentskill/skills/` for production workflow steps.

## Claude Code

Claude Code should read:

```text
CLAUDE.md
agentskill/SKILL.md
```

Use shell commands from the helper scripts. Do not manually rewrite chunk upload logic unless the helper needs to be patched.

## VS Code And GitHub Copilot

VS Code users can clone the repository and rely on:

```text
.github/copilot-instructions.md
```

The included scripts are standard-library Python and can be run from the integrated terminal.

## Generic Agent Runtimes

Generic agents should read:

```text
AGENTS.md
agentskill/SKILL.md
```

If the runtime supports a skill folder, point it at `agentskill/`. If it supports repository instructions, use `AGENTS.md`.

## Minimal Runtime Requirements

- Python 3.10 or newer is recommended.
- Network access is required for the live VirusPrimerPro API and NCBI/PubMed helper commands.
- MAFFT is required only when running the alignment pipeline.
- FastTree or IQ-TREE is optional for advanced phylogeny.
