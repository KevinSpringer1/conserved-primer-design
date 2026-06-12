#!/usr/bin/env python3
"""Primer wet-lab QC, tNGS panel planning, pooling, and export helper."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Any


DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswkmbdhvn")
IUPAC_OPTIONS = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}


def read_fasta(path: str | Path) -> list[dict[str, str]]:
    records = []
    header: str | None = None
    chunks: list[str] = []
    for raw_line in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append({"id": header.split()[0], "header": header, "sequence": "".join(chunks).upper()})
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.replace(" ", "").replace("\t", ""))
    if header is not None:
        records.append({"id": header.split()[0], "header": header, "sequence": "".join(chunks).upper()})
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def write_json(value: Any, path: str | Path) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def read_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_csv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def write_csv(rows: list[dict[str, Any]], path: str | Path, fieldnames: list[str] | None = None) -> None:
    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def field(row: dict[str, Any], *names: str) -> str:
    lookup = {str(key).casefold(): value for key, value in row.items()}
    for name in names:
        value = lookup.get(name.casefold())
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def parse_int(value: Any) -> int | None:
    text = str(value or "").strip()
    if not text:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def load_json_or_csv(path: str | Path) -> Any:
    text = Path(path).read_text(encoding="utf-8")
    if Path(path).suffix.lower() == ".json" or text.lstrip().startswith(("{", "[")):
        return json.loads(text)
    return read_csv(path)


def normalize_sequence(value: str) -> str:
    sequence = value.upper().replace("U", "T").replace(" ", "").replace("\t", "")
    invalid = sorted(set(sequence) - set(IUPAC_OPTIONS))
    if invalid:
        raise ValueError(f"Unsupported primer bases: {''.join(invalid)}")
    return sequence


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1].upper()


def load_pairs(path: str | Path) -> list[dict[str, Any]]:
    payload = load_json_or_csv(path)
    if isinstance(payload, dict):
        for key in ("selected_pairs", "pairs", "primer_pairs", "candidates"):
            if isinstance(payload.get(key), list):
                rows = payload[key]
                break
        else:
            rows = [payload]
    elif isinstance(payload, list):
        rows = payload
    else:
        raise ValueError("primer input must be CSV, JSON object, or JSON list")

    pairs: list[dict[str, Any]] = []
    for index, row in enumerate(rows, start=1):
        pair_id = field(row, "pair_id", "id", "name", "candidate_id") or f"pair_{index}"
        forward = field(row, "forward_sequence", "forward", "fwd", "left_primer")
        reverse = field(row, "reverse_sequence", "reverse", "rev", "right_primer")
        if not forward or not reverse:
            raise ValueError(f"pair {pair_id} must contain forward and reverse primer sequences")
        start = parse_int(field(row, "amplicon_start", "start", "left_start", "target_start"))
        end = parse_int(field(row, "amplicon_end", "end", "right_end", "target_end"))
        amplicon_length = parse_int(field(row, "amplicon_length", "product_size", "length"))
        if start is not None and end is not None and amplicon_length is None:
            amplicon_length = max(0, end - start + 1)
        pair = {
            "pair_id": pair_id,
            "forward_sequence": normalize_sequence(forward),
            "reverse_sequence": normalize_sequence(reverse),
            "amplicon_start": start,
            "amplicon_end": end,
            "amplicon_length": amplicon_length,
        }
        for key, value in row.items():
            if key not in pair:
                pair.setdefault(key, value)
        pairs.append(pair)
    return pairs


def gc_fraction(sequence: str) -> float:
    total = 0.0
    gc = 0.0
    for base in sequence:
        options = IUPAC_OPTIONS[base]
        total += 1.0
        gc += sum(1 for option in options if option in {"G", "C"}) / len(options)
    return gc / total if total else 0.0


def degeneracy(sequence: str) -> int:
    value = 1
    for base in sequence:
        value *= len(IUPAC_OPTIONS[base])
    return value


def tm_basic(sequence: str) -> float:
    concrete = "".join(IUPAC_OPTIONS[base][0] for base in sequence)
    a = concrete.count("A")
    t = concrete.count("T")
    g = concrete.count("G")
    c = concrete.count("C")
    length = len(concrete)
    if length < 14:
        return float(2 * (a + t) + 4 * (g + c))
    return 64.9 + 41.0 * (g + c - 16.4) / length


def longest_common_run(left: str, right: str) -> int:
    best = 0
    for i in range(len(left)):
        for j in range(len(right)):
            run = 0
            while i + run < len(left) and j + run < len(right) and left[i + run] == right[j + run]:
                run += 1
            best = max(best, run)
    return best


def complement_run(left: str, right: str) -> int:
    return longest_common_run(left, reverse_complement(right))


def three_prime_complement_run(left: str, right: str, tail_len: int = 8) -> int:
    return complement_run(left[-tail_len:], right[-tail_len:])


def primer_metrics(sequence: str, args: argparse.Namespace) -> dict[str, Any]:
    length = len(sequence)
    gc = gc_fraction(sequence)
    deg = degeneracy(sequence)
    tm = tm_basic(sequence)
    self_run = complement_run(sequence, sequence)
    self_3p = three_prime_complement_run(sequence, sequence)
    flags: list[str] = []
    if length < args.min_primer_len or length > args.max_primer_len:
        flags.append("length_out_of_range")
    if gc < args.min_gc or gc > args.max_gc:
        flags.append("gc_out_of_range")
    if tm < args.min_tm or tm > args.max_tm:
        flags.append("tm_out_of_range")
    if deg > args.max_degeneracy:
        flags.append("degeneracy_too_high")
    if self_run >= args.max_self_complement_run:
        flags.append("self_complement_run_high")
    if self_3p >= args.max_three_prime_run:
        flags.append("three_prime_self_complement_high")
    return {
        "sequence": sequence,
        "length": length,
        "gc_fraction": round(gc, 4),
        "tm_basic_c": round(tm, 2),
        "degeneracy": deg,
        "self_complement_run": self_run,
        "three_prime_self_complement_run": self_3p,
        "flags": flags,
        "pass": not flags,
    }


def pair_metrics(pair: dict[str, Any], args: argparse.Namespace) -> dict[str, Any]:
    forward = primer_metrics(pair["forward_sequence"], args)
    reverse = primer_metrics(pair["reverse_sequence"], args)
    pair_run = complement_run(pair["forward_sequence"], pair["reverse_sequence"])
    pair_3p = max(
        three_prime_complement_run(pair["forward_sequence"], pair["reverse_sequence"]),
        three_prime_complement_run(pair["reverse_sequence"], pair["forward_sequence"]),
    )
    flags: list[str] = []
    if not forward["pass"]:
        flags.append("forward_primer_qc_fail")
    if not reverse["pass"]:
        flags.append("reverse_primer_qc_fail")
    if pair_run >= args.max_pair_complement_run:
        flags.append("pair_complement_run_high")
    if pair_3p >= args.max_three_prime_run:
        flags.append("three_prime_pair_complement_high")
    length = pair.get("amplicon_length")
    if length is not None and (length < args.min_amplicon_len or length > args.max_amplicon_len):
        flags.append("amplicon_length_out_of_range")
    return {
        "pair_id": pair["pair_id"],
        "amplicon_start": pair.get("amplicon_start"),
        "amplicon_end": pair.get("amplicon_end"),
        "amplicon_length": length,
        "forward": forward,
        "reverse": reverse,
        "pair_complement_run": pair_run,
        "three_prime_pair_complement_run": pair_3p,
        "flags": flags,
        "pass": not flags,
    }


def add_qc_defaults(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--min-primer-len", type=int, default=18)
    parser.add_argument("--max-primer-len", type=int, default=30)
    parser.add_argument("--min-gc", type=float, default=0.35)
    parser.add_argument("--max-gc", type=float, default=0.65)
    parser.add_argument("--min-tm", type=float, default=50.0)
    parser.add_argument("--max-tm", type=float, default=68.0)
    parser.add_argument("--max-degeneracy", type=int, default=16)
    parser.add_argument("--max-self-complement-run", type=int, default=8)
    parser.add_argument("--max-pair-complement-run", type=int, default=8)
    parser.add_argument("--max-three-prime-run", type=int, default=5)
    parser.add_argument("--min-amplicon-len", type=int, default=100)
    parser.add_argument("--max-amplicon-len", type=int, default=600)


def cmd_qc_primers(args: argparse.Namespace) -> int:
    pairs = load_pairs(args.primers)
    results = [pair_metrics(pair, args) for pair in pairs]
    summary = {
        "status": "pass" if all(row["pass"] for row in results) else "warn",
        "pair_count": len(results),
        "pass_count": sum(1 for row in results if row["pass"]),
        "fail_count": sum(1 for row in results if not row["pass"]),
        "thresholds": {
            "primer_len": [args.min_primer_len, args.max_primer_len],
            "gc": [args.min_gc, args.max_gc],
            "tm_basic_c": [args.min_tm, args.max_tm],
            "max_degeneracy": args.max_degeneracy,
            "max_self_complement_run": args.max_self_complement_run,
            "max_pair_complement_run": args.max_pair_complement_run,
            "max_three_prime_run": args.max_three_prime_run,
            "amplicon_len": [args.min_amplicon_len, args.max_amplicon_len],
        },
        "pairs": results,
        "notes": [
            "Thermodynamic values use dependency-free heuristic formulas. For production release, rerun with Primer3/ntthal or equivalent wet-lab QC."
        ],
    }
    write_json(summary, args.output)
    if args.csv_output:
        rows = []
        for row in results:
            rows.append(
                {
                    "pair_id": row["pair_id"],
                    "pass": row["pass"],
                    "flags": ";".join(row["flags"]),
                    "forward_tm_basic_c": row["forward"]["tm_basic_c"],
                    "reverse_tm_basic_c": row["reverse"]["tm_basic_c"],
                    "forward_gc": row["forward"]["gc_fraction"],
                    "reverse_gc": row["reverse"]["gc_fraction"],
                    "forward_degeneracy": row["forward"]["degeneracy"],
                    "reverse_degeneracy": row["reverse"]["degeneracy"],
                    "amplicon_length": row["amplicon_length"],
                }
            )
        write_csv(rows, args.csv_output)
    return 0 if summary["status"] == "pass" or not args.fail_on_warn else 1


def genome_length_from_args(args: argparse.Namespace) -> int:
    if args.genome_length:
        return args.genome_length
    if args.reference_fasta:
        records = read_fasta(args.reference_fasta)
        return len(records[0]["sequence"].replace("-", ""))
    raise ValueError("Pass --genome-length or --reference-fasta")


def interval_coverage(intervals: list[tuple[int, int]], genome_length: int) -> tuple[int, list[dict[str, int]]]:
    if not intervals:
        return 0, [{"start": 1, "end": genome_length}]
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        start = max(1, start)
        end = min(genome_length, end)
        if not merged or start > merged[-1][1] + 1:
            merged.append((start, end))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
    covered = sum(end - start + 1 for start, end in merged)
    gaps: list[dict[str, int]] = []
    cursor = 1
    for start, end in merged:
        if start > cursor:
            gaps.append({"start": cursor, "end": start - 1})
        cursor = end + 1
    if cursor <= genome_length:
        gaps.append({"start": cursor, "end": genome_length})
    return covered, gaps


def cmd_design_panel(args: argparse.Namespace) -> int:
    candidates = load_pairs(args.candidates)
    genome_len = genome_length_from_args(args)
    usable = []
    rejected = []
    for pair in candidates:
        start = pair.get("amplicon_start")
        end = pair.get("amplicon_end")
        if start is None or end is None:
            rejected.append({**pair, "reject_reason": "missing_amplicon_coordinates"})
            continue
        if end < start:
            rejected.append({**pair, "reject_reason": "invalid_amplicon_coordinates"})
            continue
        usable.append(pair)
    usable.sort(key=lambda item: (item["amplicon_start"], -(item["amplicon_end"] - item["amplicon_start"])))

    selected: list[dict[str, Any]] = []
    cursor = 1
    while cursor <= genome_len:
        covering = [pair for pair in usable if pair["amplicon_start"] <= cursor <= pair["amplicon_end"]]
        if not covering:
            next_starts = [pair["amplicon_start"] for pair in usable if pair["amplicon_start"] > cursor]
            if not next_starts:
                break
            cursor = min(next_starts)
            continue
        best = max(
            covering,
            key=lambda pair: (
                pair["amplicon_end"],
                -(pair.get("amplicon_length") or 0),
                pair["pair_id"],
            ),
        )
        if selected and selected[-1]["pair_id"] == best["pair_id"]:
            cursor += 1
            continue
        selected.append(best)
        cursor = max(cursor + 1, best["amplicon_end"] - args.required_overlap + 1)

    intervals = [(pair["amplicon_start"], pair["amplicon_end"]) for pair in selected]
    covered, gaps = interval_coverage(intervals, genome_len)
    selected_rows = []
    for index, pair in enumerate(selected, start=1):
        selected_rows.append({**pair, "panel_order": index})
    report = {
        "status": "pass" if covered / genome_len >= args.min_coverage else "warn",
        "genome_length": genome_len,
        "candidate_count": len(candidates),
        "usable_candidate_count": len(usable),
        "selected_count": len(selected_rows),
        "coverage_bases": covered,
        "coverage_fraction": round(covered / genome_len, 6) if genome_len else 0,
        "required_overlap": args.required_overlap,
        "gaps": gaps,
        "selected_pairs": selected_rows,
        "rejected_candidates": rejected,
    }
    write_json(report, args.output)
    if args.csv_output:
        write_csv(selected_rows, args.csv_output)
    return 0 if report["status"] == "pass" or not args.fail_on_warn else 1


def interaction_risk(pair_a: dict[str, Any], pair_b: dict[str, Any], max_run: int) -> dict[str, Any] | None:
    primers_a = [pair_a["forward_sequence"], pair_a["reverse_sequence"]]
    primers_b = [pair_b["forward_sequence"], pair_b["reverse_sequence"]]
    best = 0
    for left in primers_a:
        for right in primers_b:
            best = max(best, complement_run(left, right), three_prime_complement_run(left, right))
    if best >= max_run:
        return {"left": pair_a["pair_id"], "right": pair_b["pair_id"], "max_complement_run": best}
    return None


def load_panel_pairs(path: str | Path) -> list[dict[str, Any]]:
    payload = read_json(path)
    if isinstance(payload, dict) and isinstance(payload.get("selected_pairs"), list):
        return payload["selected_pairs"]
    return load_pairs(path)


def cmd_assign_pools(args: argparse.Namespace) -> int:
    pairs = load_panel_pairs(args.panel_json)
    edges: list[dict[str, Any]] = []
    adjacency: dict[str, set[str]] = {pair["pair_id"]: set() for pair in pairs}
    for i, left in enumerate(pairs):
        for right in pairs[i + 1 :]:
            risk = interaction_risk(left, right, args.max_cross_complement_run)
            if risk:
                edges.append(risk)
                adjacency[left["pair_id"]].add(right["pair_id"])
                adjacency[right["pair_id"]].add(left["pair_id"])

    assignments: dict[str, int] = {}
    for pair in sorted(pairs, key=lambda item: (-len(adjacency[item["pair_id"]]), item["pair_id"])):
        used = {assignments[other] for other in adjacency[pair["pair_id"]] if other in assignments}
        pool = next((candidate for candidate in range(1, args.max_pools + 1) if candidate not in used), None)
        if pool is None:
            pool = args.max_pools + 1
        assignments[pair["pair_id"]] = pool

    assigned_pairs = [{**pair, "pool": assignments[pair["pair_id"]]} for pair in pairs]
    overflow = [row for row in assigned_pairs if row["pool"] > args.max_pools]
    report = {
        "status": "pass" if not overflow else "warn",
        "pair_count": len(pairs),
        "max_pools": args.max_pools,
        "interaction_edge_count": len(edges),
        "interactions": edges,
        "assigned_pairs": assigned_pairs,
        "overflow_pair_ids": [row["pair_id"] for row in overflow],
    }
    write_json(report, args.output)
    if args.csv_output:
        write_csv(assigned_pairs, args.csv_output)
    return 0 if report["status"] == "pass" or not args.fail_on_warn else 1


def well_name(index: int) -> str:
    row = "ABCDEFGH"[index % 8]
    col = index // 8 + 1
    return f"{row}{col:02d}"


def cmd_export_wetlab(args: argparse.Namespace) -> int:
    payload = read_json(args.panel_json)
    pairs = payload.get("assigned_pairs") or payload.get("selected_pairs") or load_panel_pairs(args.panel_json)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    order_rows: list[dict[str, Any]] = []
    pool_rows: list[dict[str, Any]] = []
    plate_rows: list[dict[str, Any]] = []
    primer_index = 0
    for pair in pairs:
        pool = pair.get("pool", 1)
        for role, sequence in (("F", pair["forward_sequence"]), ("R", pair["reverse_sequence"])):
            primer_name = f"{args.prefix}_{pair['pair_id']}_{role}"
            row = {
                "primer_name": primer_name,
                "pair_id": pair["pair_id"],
                "role": role,
                "sequence": sequence,
                "pool": pool,
                "scale": args.scale,
                "purification": args.purification,
            }
            order_rows.append(row)
            pool_rows.append({"pool": pool, "primer_name": primer_name, "stock_uM": args.stock_um, "final_nM": args.final_nm})
            plate_rows.append({**row, "well": well_name(primer_index)})
            primer_index += 1
    write_csv(order_rows, out_dir / "primer_order.csv")
    write_csv(pool_rows, out_dir / "pooling_plan.csv")
    write_csv(plate_rows, out_dir / "plate_map_96well.csv")
    write_json(
        {
            "status": "pass",
            "primer_count": len(order_rows),
            "pair_count": len(pairs),
            "files": ["primer_order.csv", "pooling_plan.csv", "plate_map_96well.csv"],
        },
        out_dir / "wetlab_export_summary.json",
    )
    return 0


def summarize_json(path: str | None) -> dict[str, Any] | None:
    if not path:
        return None
    payload = read_json(path)
    if isinstance(payload, dict):
        return {
            "path": path,
            "status": payload.get("status"),
            "counts": {
                key: value
                for key, value in payload.items()
                if key.endswith("_count") or key in {"hit_count", "coverage_fraction", "selected_count"}
            },
            "warnings": payload.get("warnings", []),
            "errors": payload.get("errors", []),
        }
    return {"path": path, "status": None, "counts": {}}


def cmd_validation_report(args: argparse.Namespace) -> int:
    sections = {
        "taxonomy": summarize_json(args.taxonomy_report),
        "accessions": summarize_json(args.accession_manifest),
        "primer_qc": summarize_json(args.primer_qc),
        "specificity": summarize_json(args.specificity_report),
        "panel": summarize_json(args.panel_json),
    }
    failed = [
        name
        for name, section in sections.items()
        if section and section.get("status") in {"fail", "failed"}
    ]
    warnings = [
        name
        for name, section in sections.items()
        if section and section.get("status") in {"warn", "warning"}
    ]
    status = "fail" if failed else ("warn" if warnings else "pass")
    lines = [
        f"# {args.title}",
        "",
        f"Overall status: `{status}`",
        "",
        "## Inputs",
    ]
    for name, section in sections.items():
        if not section:
            lines.append(f"- {name}: not provided")
            continue
        lines.append(f"- {name}: `{section.get('status')}` from `{section.get('path')}`")
        counts = section.get("counts") or {}
        for key, value in counts.items():
            lines.append(f"  - {key}: {value}")
    if failed:
        lines.extend(["", "## Blocking Failures", *[f"- {name}" for name in failed]])
    if warnings:
        lines.extend(["", "## Review Warnings", *[f"- {name}" for name in warnings]])
    lines.extend(
        [
            "",
            "## Release Gate",
            "- Confirm accession set and genotype definitions are citation-backed.",
            "- Confirm production specificity with BLAST/Bowtie2 databases, not only local smoke screens.",
            "- Confirm thermodynamic QC with Primer3/ntthal or equivalent before ordering.",
        ]
    )
    Path(args.output).write_text("\n".join(lines) + "\n", encoding="utf-8")
    if args.json_output:
        write_json({"status": status, "sections": sections, "failed": failed, "warnings": warnings}, args.json_output)
    return 0 if status != "fail" or not args.fail_on_fail else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Primer QC and tNGS panel helper")
    sub = parser.add_subparsers(dest="command", required=True)

    qc = sub.add_parser("qc-primers", help="Run dependency-free primer wet-lab heuristics")
    qc.add_argument("--primers", required=True)
    qc.add_argument("--output", required=True)
    qc.add_argument("--csv-output")
    qc.add_argument("--fail-on-warn", action="store_true")
    add_qc_defaults(qc)
    qc.set_defaults(func=cmd_qc_primers)

    design = sub.add_parser("design-panel", help="Greedy tNGS amplicon panel selection from candidate pairs")
    design.add_argument("--candidates", required=True)
    design.add_argument("--output", required=True)
    design.add_argument("--csv-output")
    design.add_argument("--genome-length", type=int)
    design.add_argument("--reference-fasta")
    design.add_argument("--required-overlap", type=int, default=20)
    design.add_argument("--min-coverage", type=float, default=0.95)
    design.add_argument("--fail-on-warn", action="store_true")
    design.set_defaults(func=cmd_design_panel)

    pools = sub.add_parser("assign-pools", help="Assign panel pairs to primer pools using interaction graph coloring")
    pools.add_argument("--panel-json", required=True)
    pools.add_argument("--output", required=True)
    pools.add_argument("--csv-output")
    pools.add_argument("--max-pools", type=int, default=2)
    pools.add_argument("--max-cross-complement-run", type=int, default=8)
    pools.add_argument("--fail-on-warn", action="store_true")
    pools.set_defaults(func=cmd_assign_pools)

    export = sub.add_parser("export-wetlab", help="Export order sheet, pooling plan, and 96-well plate map")
    export.add_argument("--panel-json", required=True)
    export.add_argument("--output-dir", required=True)
    export.add_argument("--prefix", default="VPP")
    export.add_argument("--scale", default="25nm")
    export.add_argument("--purification", default="STD")
    export.add_argument("--stock-uM", dest="stock_um", type=float, default=100.0)
    export.add_argument("--final-nM", dest="final_nm", type=float, default=100.0)
    export.set_defaults(func=cmd_export_wetlab)

    report = sub.add_parser("validation-report", help="Combine curation/QC/panel reports into a release gate report")
    report.add_argument("--title", default="VirusPrimerPro Design Validation Report")
    report.add_argument("--taxonomy-report")
    report.add_argument("--accession-manifest")
    report.add_argument("--primer-qc")
    report.add_argument("--specificity-report")
    report.add_argument("--panel-json")
    report.add_argument("--output", required=True)
    report.add_argument("--json-output")
    report.add_argument("--fail-on-fail", action="store_true")
    report.set_defaults(func=cmd_validation_report)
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
