#!/usr/bin/env python3
"""Local primer specificity screening against background FASTA files."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any


DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
IUPAC_SETS = {
    "A": {"A"},
    "C": {"C"},
    "G": {"G"},
    "T": {"T"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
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


def read_csv(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def write_json(value: Any, path: str | Path) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def field(row: dict[str, Any], *names: str) -> str:
    lookup = {str(key).casefold(): value for key, value in row.items()}
    for name in names:
        value = lookup.get(name.casefold())
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def load_json_or_csv(path: str | Path) -> Any:
    text = Path(path).read_text(encoding="utf-8")
    if Path(path).suffix.lower() == ".json" or text.lstrip().startswith(("{", "[")):
        return json.loads(text)
    return read_csv(path)


def normalize_sequence(value: str) -> str:
    sequence = value.upper().replace("U", "T").replace(" ", "").replace("\t", "")
    invalid = sorted(set(sequence) - set(IUPAC_SETS))
    if invalid:
        raise ValueError(f"Primer contains unsupported bases: {''.join(invalid)}")
    return sequence


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1].upper()


def load_primers(path: str | Path) -> list[dict[str, str]]:
    payload = load_json_or_csv(path)
    rows: list[dict[str, Any]]
    if isinstance(payload, dict):
        if isinstance(payload.get("primers"), list):
            rows = payload["primers"]
        elif isinstance(payload.get("pairs"), list):
            rows = payload["pairs"]
        elif isinstance(payload.get("selected_pairs"), list):
            rows = payload["selected_pairs"]
        else:
            rows = [payload]
    elif isinstance(payload, list):
        rows = payload
    else:
        raise ValueError("primer input must be CSV, a JSON object, or a JSON list")

    primers: list[dict[str, str]] = []
    for index, row in enumerate(rows, start=1):
        pair_id = field(row, "pair_id", "id", "name") or f"pair_{index}"
        single_sequence = field(row, "sequence", "primer_sequence")
        if single_sequence:
            primers.append(
                {
                    "primer_id": field(row, "primer_id", "name", "id") or pair_id,
                    "pair_id": pair_id,
                    "role": field(row, "role", "direction") or "primer",
                    "sequence": normalize_sequence(single_sequence),
                }
            )
            continue
        forward = field(row, "forward_sequence", "forward", "fwd", "left_primer")
        reverse = field(row, "reverse_sequence", "reverse", "rev", "right_primer")
        if forward:
            primers.append(
                {
                    "primer_id": f"{pair_id}_F",
                    "pair_id": pair_id,
                    "role": "forward",
                    "sequence": normalize_sequence(forward),
                }
            )
        if reverse:
            primers.append(
                {
                    "primer_id": f"{pair_id}_R",
                    "pair_id": pair_id,
                    "role": "reverse",
                    "sequence": normalize_sequence(reverse),
                }
            )
        if not forward and not reverse:
            raise ValueError(f"row {index} contains no primer sequence fields")
    return primers


def compatible(primer_base: str, target_base: str) -> bool:
    if target_base == "-":
        return False
    primer_set = IUPAC_SETS.get(primer_base, {primer_base})
    target_set = IUPAC_SETS.get(target_base, {target_base})
    return bool(primer_set & target_set)


def mismatch_count(query: str, target: str) -> int:
    return sum(0 if compatible(a, b) else 1 for a, b in zip(query, target))


def find_hits(
    primer: dict[str, str],
    background: list[dict[str, str]],
    max_mismatches: int,
    seed_length: int,
    max_hits_per_primer: int,
) -> list[dict[str, Any]]:
    sequence = primer["sequence"]
    orientations = [("+", sequence), ("-", reverse_complement(sequence))]
    hits: list[dict[str, Any]] = []
    for record in background:
        target = record["sequence"].upper()
        for strand, query in orientations:
            if len(target) < len(query):
                continue
            query_seed = query[-seed_length:] if seed_length else ""
            for start in range(0, len(target) - len(query) + 1):
                window = target[start : start + len(query)]
                mismatches = mismatch_count(query, window)
                if mismatches > max_mismatches:
                    continue
                seed_mismatches = mismatch_count(query_seed, window[-seed_length:]) if seed_length else 0
                if seed_length and seed_mismatches:
                    continue
                hits.append(
                    {
                        "primer_id": primer["primer_id"],
                        "pair_id": primer["pair_id"],
                        "role": primer["role"],
                        "background_id": record["id"],
                        "strand": strand,
                        "start_1based": start + 1,
                        "end_1based": start + len(query),
                        "mismatches": mismatches,
                        "seed_length": seed_length,
                        "matched_sequence": window,
                    }
                )
                if len(hits) >= max_hits_per_primer:
                    return hits
    return hits


def cmd_kmer_screen(args: argparse.Namespace) -> int:
    primers = load_primers(args.primers)
    background = read_fasta(args.background_fasta)
    all_hits: list[dict[str, Any]] = []
    per_primer: list[dict[str, Any]] = []
    for primer in primers:
        hits = find_hits(
            primer,
            background,
            max_mismatches=args.max_mismatches,
            seed_length=args.seed_length,
            max_hits_per_primer=args.max_hits_per_primer,
        )
        all_hits.extend(hits)
        per_primer.append(
            {
                "primer_id": primer["primer_id"],
                "pair_id": primer["pair_id"],
                "role": primer["role"],
                "sequence": primer["sequence"],
                "hit_count": len(hits),
                "risk": "hit" if hits else "clear",
            }
        )
    report = {
        "status": "fail" if all_hits and args.fail_on_hit else "pass",
        "method": "local_sliding_window_iupac",
        "background_fasta": str(args.background_fasta),
        "background_record_count": len(background),
        "primer_count": len(primers),
        "max_mismatches": args.max_mismatches,
        "seed_length": args.seed_length,
        "hit_count": len(all_hits),
        "per_primer": per_primer,
        "hits": all_hits,
        "notes": [
            "Use this as a deterministic local screen. For production specificity, also run BLAST/Bowtie2 against host, near-neighbor, and common co-infection databases."
        ],
    }
    write_json(report, args.output)
    return 1 if all_hits and args.fail_on_hit else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Screen primers against local background FASTA")
    sub = parser.add_subparsers(dest="command", required=True)

    kmer = sub.add_parser("kmer-screen", help="Sliding-window primer/background specificity screen")
    kmer.add_argument("--primers", required=True, help="Primer CSV/JSON or panel JSON")
    kmer.add_argument("--background-fasta", required=True)
    kmer.add_argument("--output", required=True)
    kmer.add_argument("--max-mismatches", type=int, default=0)
    kmer.add_argument("--seed-length", type=int, default=10)
    kmer.add_argument("--max-hits-per-primer", type=int, default=100)
    kmer.add_argument("--fail-on-hit", action="store_true")
    kmer.set_defaults(func=cmd_kmer_screen)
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
