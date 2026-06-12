#!/usr/bin/env python3
"""Advanced phylogeny helper for production PhyloGuide preparation."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


LEAF_RE = re.compile(r"(?<=[(,])\s*('([^']+)'|\"([^\"]+)\"|([^():,;\s]+))\s*(?=[:),;])")


def read_fasta_ids(path: str | Path) -> list[str]:
    ids: list[str] = []
    for raw_line in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if line.startswith(">"):
            seq_id = line[1:].strip().split()[0]
            if seq_id:
                ids.append(seq_id)
    if not ids:
        raise ValueError(f"No FASTA IDs found in {path}")
    return ids


def write_json(value: Any, path: str | Path) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def tree_leaf_labels(newick: str) -> list[str]:
    labels = []
    for match in LEAF_RE.finditer(newick):
        label = match.group(2) or match.group(3) or match.group(4) or ""
        label = label.strip()
        if label:
            labels.append(label)
    if not labels and newick.strip() and "," not in newick:
        label = newick.strip().rstrip(";").split(":", 1)[0].strip()
        if label:
            labels.append(label)
    return labels


def validate_tree_against_msa(msa: str | Path, tree: str | Path) -> dict[str, Any]:
    msa_ids = read_fasta_ids(msa)
    newick = Path(tree).read_text(encoding="utf-8")
    labels = tree_leaf_labels(newick)
    msa_set = set(msa_ids)
    label_set = set(labels)
    missing_from_tree = sorted(msa_set - label_set)
    extra_in_tree = sorted(label_set - msa_set)
    duplicate_tree_labels = sorted({label for label in labels if labels.count(label) > 1})
    duplicate_msa_ids = sorted({seq_id for seq_id in msa_ids if msa_ids.count(seq_id) > 1})
    errors: list[str] = []
    if missing_from_tree:
        errors.append("tree_missing_msa_ids")
    if extra_in_tree:
        errors.append("tree_has_extra_ids")
    if duplicate_tree_labels:
        errors.append("duplicate_tree_labels")
    if duplicate_msa_ids:
        errors.append("duplicate_msa_ids")
    return {
        "status": "pass" if not errors else "fail",
        "msa_sequence_count": len(msa_ids),
        "tree_leaf_count": len(labels),
        "missing_from_tree": missing_from_tree,
        "extra_in_tree": extra_in_tree,
        "duplicate_tree_labels": duplicate_tree_labels,
        "duplicate_msa_ids": duplicate_msa_ids,
        "errors": errors,
    }


def cmd_validate_tree(args: argparse.Namespace) -> int:
    report = validate_tree_against_msa(args.msa, args.tree)
    write_json(report, args.output)
    return 0 if report["status"] == "pass" else 1


def executable(name: str) -> str | None:
    return shutil.which(name)


def cmd_tool_plan(args: argparse.Namespace) -> int:
    tools = {
        "fasttree": executable(args.fasttree_bin),
        "iqtree2": executable(args.iqtree_bin) or executable("iqtree"),
        "trimal": executable(args.trimal_bin),
        "nextclade": executable(args.nextclade_bin),
    }
    recommendations = []
    if tools["iqtree2"]:
        recommendations.append("Use IQ-TREE for publication-grade maximum likelihood trees when runtime is acceptable.")
    elif tools["fasttree"]:
        recommendations.append("Use FastTree for large exploratory trees; confirm critical clades with IQ-TREE if needed.")
    else:
        recommendations.append("Install FastTree or IQ-TREE before replacing prepare-phylo's deterministic NJ tree.")
    if not tools["trimal"]:
        recommendations.append("Install trimAl or document manual trimming policy for noisy alignments.")
    if not tools["nextclade"]:
        recommendations.append("Use Nextclade when the virus has a maintained dataset and clade nomenclature.")
    write_json({"status": "pass", "tools": tools, "recommendations": recommendations}, args.output)
    return 0


def run_command(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, check=False, text=True, capture_output=True)


def cmd_run_fasttree(args: argparse.Namespace) -> int:
    bin_path = executable(args.fasttree_bin)
    if not bin_path:
        raise ValueError(f"{args.fasttree_bin} not found on PATH")
    result = run_command([bin_path, "-nt", str(args.msa)])
    Path(args.output_tree).write_text(result.stdout, encoding="utf-8")
    write_json(
        {
            "status": "pass" if result.returncode == 0 else "fail",
            "command": [bin_path, "-nt", str(args.msa)],
            "returncode": result.returncode,
            "stderr": result.stderr[-4000:],
        },
        args.report,
    )
    return result.returncode


def cmd_run_iqtree(args: argparse.Namespace) -> int:
    bin_path = executable(args.iqtree_bin) or executable("iqtree")
    if not bin_path:
        raise ValueError(f"{args.iqtree_bin} or iqtree not found on PATH")
    cmd = [
        bin_path,
        "-s",
        str(args.msa),
        "-m",
        args.model,
        "-nt",
        str(args.threads),
        "-pre",
        str(args.prefix),
    ]
    if args.bootstrap:
        cmd.extend(["-B", str(args.bootstrap)])
    result = run_command(cmd)
    write_json(
        {
            "status": "pass" if result.returncode == 0 else "fail",
            "command": cmd,
            "returncode": result.returncode,
            "stdout_tail": result.stdout[-4000:],
            "stderr_tail": result.stderr[-4000:],
            "treefile": f"{args.prefix}.treefile",
        },
        args.report,
    )
    return result.returncode


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Advanced phylogeny helper")
    sub = parser.add_subparsers(dest="command", required=True)

    validate = sub.add_parser("validate-tree", help="Validate Newick tree leaves against aligned FASTA IDs")
    validate.add_argument("--msa", required=True)
    validate.add_argument("--tree", required=True)
    validate.add_argument("--output", required=True)
    validate.set_defaults(func=cmd_validate_tree)

    plan = sub.add_parser("tool-plan", help="Detect external phylogeny tools and write a run plan")
    plan.add_argument("--output", required=True)
    plan.add_argument("--fasttree-bin", default="FastTree")
    plan.add_argument("--iqtree-bin", default="iqtree2")
    plan.add_argument("--trimal-bin", default="trimal")
    plan.add_argument("--nextclade-bin", default="nextclade")
    plan.set_defaults(func=cmd_tool_plan)

    fasttree = sub.add_parser("run-fasttree", help="Run FastTree nucleotide tree")
    fasttree.add_argument("--msa", required=True)
    fasttree.add_argument("--output-tree", required=True)
    fasttree.add_argument("--report", required=True)
    fasttree.add_argument("--fasttree-bin", default="FastTree")
    fasttree.set_defaults(func=cmd_run_fasttree)

    iqtree = sub.add_parser("run-iqtree", help="Run IQ-TREE maximum likelihood tree")
    iqtree.add_argument("--msa", required=True)
    iqtree.add_argument("--prefix", required=True)
    iqtree.add_argument("--report", required=True)
    iqtree.add_argument("--iqtree-bin", default="iqtree2")
    iqtree.add_argument("--model", default="MFP")
    iqtree.add_argument("--threads", type=int, default=2)
    iqtree.add_argument("--bootstrap", type=int, default=0)
    iqtree.set_defaults(func=cmd_run_iqtree)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
