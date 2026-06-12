#!/usr/bin/env python3
"""NCBI download, MAFFT alignment, and viral genome alignment QC helper."""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any


NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
IUPAC_DNA = set("ACGTRYSWKMBDHVN-.")
DISTANCE_BASES = set("ACGT")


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
                records.append({"header": header, "sequence": "".join(chunks)})
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line.replace(" ", "").replace("\t", ""))
    if header is not None:
        records.append({"header": header, "sequence": "".join(chunks)})
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def write_fasta(records: list[dict[str, Any]], path: str | Path) -> None:
    with Path(path).open("w", encoding="utf-8") as handle:
        for record in records:
            seq_id = record.get("id") or primary_fasta_id(record["header"])
            description = record.get("description")
            header = seq_id if not description else f"{seq_id} {description}"
            handle.write(f">{header}\n")
            sequence = record["sequence"]
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def primary_fasta_id(header: str) -> str:
    value = header.strip().split()[0] if header.strip() else ""
    if not value:
        raise ValueError("FASTA header contains no primary ID")
    return value


def sanitize_id(value: str) -> str:
    sanitized = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    sanitized = sanitized.strip("._-")
    if not sanitized:
        sanitized = "seq"
    if sanitized[0].isdigit():
        sanitized = f"seq_{sanitized}"
    return sanitized


def clean_sequence(sequence: str, replace_invalid: bool = True) -> tuple[str, list[str]]:
    cleaned = sequence.upper().replace("U", "T")
    invalid = sorted(set(cleaned) - IUPAC_DNA)
    if invalid and not replace_invalid:
        raise ValueError(f"Unsupported sequence characters: {''.join(invalid)}")
    if invalid:
        cleaned = "".join(base if base in IUPAC_DNA else "N" for base in cleaned)
    return cleaned, invalid


def normalize_records(
    records: list[dict[str, str]],
    replace_invalid: bool = True,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    used: dict[str, int] = {}
    normalized = []
    mapping = []
    for index, record in enumerate(records, start=1):
        original_header = record["header"]
        original_id = primary_fasta_id(original_header)
        base_id = sanitize_id(original_id)
        count = used.get(base_id, 0) + 1
        used[base_id] = count
        seq_id = base_id if count == 1 else f"{base_id}_{count}"
        sequence, invalid = clean_sequence(record["sequence"], replace_invalid=replace_invalid)
        normalized.append(
            {
                "id": seq_id,
                "description": original_header,
                "original_id": original_id,
                "original_header": original_header,
                "sequence": sequence,
                "invalid_chars_replaced": invalid,
                "input_order": index,
            }
        )
        mapping.append(
            {
                "input_order": index,
                "original_header": original_header,
                "original_id": original_id,
                "normalized_id": seq_id,
                "invalid_chars_replaced": invalid,
            }
        )
    return normalized, mapping


def median(values: list[float]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def p_distance(left: str, right: str) -> dict[str, Any]:
    comparable = 0
    differences = 0
    for a, b in zip(left, right):
        if a in DISTANCE_BASES and b in DISTANCE_BASES:
            comparable += 1
            if a != b:
                differences += 1
    if comparable == 0:
        return {"distance": None, "differences": None, "comparable_sites": 0}
    return {
        "distance": differences / comparable,
        "differences": differences,
        "comparable_sites": comparable,
    }


def alignment_report(
    records: list[dict[str, Any]],
    reference_id: str | None = None,
    max_gap_fraction: float = 0.5,
    max_n_fraction: float = 0.25,
    min_ungapped_length_ratio: float = 0.8,
    max_distance_from_reference: float | None = 0.35,
) -> dict[str, Any]:
    ids = [record["id"] for record in records]
    lengths = [len(record["sequence"]) for record in records]
    aligned = len(set(lengths)) == 1
    ungapped_lengths = [
        sum(1 for base in record["sequence"] if base != "-") for record in records
    ]
    median_ungapped = median([float(value) for value in ungapped_lengths])
    reference_record = None
    if reference_id:
        reference_record = next((record for record in records if record["id"] == reference_id), None)
        if reference_record is None:
            raise ValueError(f"reference_id {reference_id!r} is not present after ID normalization")
    elif records:
        reference_record = records[0]

    per_sequence = []
    abnormal_count = 0
    for record, total_len, ungapped_len in zip(records, lengths, ungapped_lengths):
        sequence = record["sequence"]
        gap_count = sequence.count("-")
        n_count = sequence.count("N")
        invalid = record.get("invalid_chars_replaced", [])
        reasons = []
        if ungapped_len == 0:
            reasons.append("empty_after_removing_gaps")
        gap_fraction = gap_count / total_len if total_len else 1.0
        n_fraction = n_count / ungapped_len if ungapped_len else 1.0
        if gap_fraction > max_gap_fraction:
            reasons.append("high_gap_fraction")
        if n_fraction > max_n_fraction:
            reasons.append("high_n_fraction")
        if median_ungapped and ungapped_len < median_ungapped * min_ungapped_length_ratio:
            reasons.append("short_ungapped_length")
        if invalid:
            reasons.append("invalid_chars_replaced")
        distance_payload = None
        if aligned and reference_record is not None and record["id"] != reference_record["id"]:
            distance_payload = p_distance(reference_record["sequence"], sequence)
            distance = distance_payload.get("distance")
            if (
                max_distance_from_reference is not None
                and distance is not None
                and distance > max_distance_from_reference
            ):
                reasons.append("far_from_reference")
        if reasons:
            abnormal_count += 1
        per_sequence.append(
            {
                "id": record["id"],
                "original_id": record.get("original_id"),
                "length": total_len,
                "ungapped_length": ungapped_len,
                "gap_fraction": gap_fraction,
                "n_fraction": n_fraction,
                "distance_to_reference": distance_payload,
                "abnormal_reasons": reasons,
            }
        )

    return {
        "record_count": len(records),
        "aligned": aligned,
        "alignment_length": lengths[0] if aligned and lengths else None,
        "lengths": {
            "min": min(lengths) if lengths else 0,
            "max": max(lengths) if lengths else 0,
            "median_ungapped": median_ungapped,
        },
        "reference_id": reference_record["id"] if reference_record else None,
        "thresholds": {
            "max_gap_fraction": max_gap_fraction,
            "max_n_fraction": max_n_fraction,
            "min_ungapped_length_ratio": min_ungapped_length_ratio,
            "max_distance_from_reference": max_distance_from_reference,
        },
        "abnormal_count": abnormal_count,
        "sequences": per_sequence,
        "ok": aligned and abnormal_count == 0,
    }


def repair_records(
    records: list[dict[str, Any]],
    report: dict[str, Any],
    drop_abnormal: bool = False,
    drop_reasons: set[str] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    reason_by_id = {
        row["id"]: set(row.get("abnormal_reasons", [])) for row in report.get("sequences", [])
    }
    kept = []
    dropped = []
    for record in records:
        reasons = reason_by_id.get(record["id"], set())
        should_drop = False
        if drop_abnormal and reasons:
            should_drop = True
        if drop_reasons and reasons.intersection(drop_reasons):
            should_drop = True
        if should_drop:
            dropped.append({"id": record["id"], "reasons": sorted(reasons)})
        else:
            kept.append(record)
    if len(kept) < 2:
        raise ValueError("Repair would leave fewer than two sequences")
    return kept, {"dropped": dropped, "kept_count": len(kept)}


def write_json(path: str | Path, value: Any) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def ncbi_url(endpoint: str, params: dict[str, Any]) -> str:
    clean_params = {key: value for key, value in params.items() if value not in (None, "")}
    return f"{NCBI_EUTILS}/{endpoint}?{urllib.parse.urlencode(clean_params)}"


def fetch_text(url: str, timeout: float = 60.0) -> str:
    with urllib.request.urlopen(url, timeout=timeout) as response:
        return response.read().decode("utf-8")


def ncbi_search(
    query: str,
    db: str = "nuccore",
    max_records: int = 50,
    email: str | None = None,
    api_key: str | None = None,
) -> list[str]:
    url = ncbi_url(
        "esearch.fcgi",
        {
            "db": db,
            "term": query,
            "retmax": max_records,
            "retmode": "xml",
            "tool": "virusprimerpro_agent_skill",
            "email": email,
            "api_key": api_key,
        },
    )
    root = ET.fromstring(fetch_text(url))
    ids = [node.text for node in root.findall(".//Id") if node.text]
    if not ids:
        raise ValueError(f"NCBI search returned no records for query: {query}")
    return ids


def ncbi_fetch_fasta(
    ids: list[str],
    db: str = "nuccore",
    email: str | None = None,
    api_key: str | None = None,
    chunk_size: int = 100,
) -> str:
    chunks = []
    delay = 0.12 if api_key else 0.34
    for start in range(0, len(ids), chunk_size):
        chunk = ids[start : start + chunk_size]
        url = ncbi_url(
            "efetch.fcgi",
            {
                "db": db,
                "id": ",".join(chunk),
                "rettype": "fasta",
                "retmode": "text",
                "tool": "virusprimerpro_agent_skill",
                "email": email,
                "api_key": api_key,
            },
        )
        chunks.append(fetch_text(url))
        if start + chunk_size < len(ids):
            time.sleep(delay)
    fasta = "\n".join(chunks).strip() + "\n"
    if not fasta.startswith(">"):
        raise ValueError("NCBI efetch did not return FASTA content")
    return fasta


def load_accessions(args: argparse.Namespace) -> list[str]:
    accessions = list(args.accession or [])
    if args.accessions_file:
        for line in args.accessions_file.read_text(encoding="utf-8").splitlines():
            value = line.strip()
            if value and not value.startswith("#"):
                accessions.append(value)
    return accessions


def run_download_ncbi(args: argparse.Namespace) -> dict[str, Any]:
    ids = load_accessions(args)
    source = "accession"
    if args.query:
        searched = ncbi_search(
            args.query,
            db=args.db,
            max_records=args.max_records,
            email=args.email,
            api_key=args.api_key,
        )
        ids.extend(searched)
        source = "query"
    ids = list(dict.fromkeys(ids))
    if not ids:
        raise ValueError("Pass --accession/--accessions-file or --query")
    fasta = ncbi_fetch_fasta(ids, db=args.db, email=args.email, api_key=args.api_key)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(fasta, encoding="utf-8")
    records = read_fasta(args.output)
    manifest = {
        "source": source,
        "db": args.db,
        "query": args.query,
        "requested_ids": ids,
        "record_count": len(records),
        "output": str(args.output),
        "headers": [record["header"] for record in records],
    }
    if args.manifest:
        write_json(args.manifest, manifest)
    return manifest


def mafft_install_plan(method: str = "auto") -> dict[str, Any]:
    existing = shutil.which("mafft")
    if existing:
        return {"installed": True, "mafft": existing, "command": None}
    commands = []
    if method in {"auto", "brew"} and shutil.which("brew"):
        commands.append(["brew", "install", "mafft"])
    if method in {"auto", "mamba"} and shutil.which("mamba"):
        commands.append(["mamba", "install", "-y", "-c", "conda-forge", "mafft"])
    if method in {"auto", "conda"} and shutil.which("conda"):
        commands.append(["conda", "install", "-y", "-c", "conda-forge", "mafft"])
    if method in {"auto", "apt"} and shutil.which("apt-get"):
        commands.append(["sudo", "apt-get", "update", "&&", "sudo", "apt-get", "install", "-y", "mafft"])
    if not commands:
        return {
            "installed": False,
            "mafft": None,
            "command": None,
            "message": "No supported installer found. Install MAFFT with brew, conda/mamba, or apt.",
        }
    return {"installed": False, "mafft": None, "command": commands[0], "alternatives": commands}


def run_install_mafft(args: argparse.Namespace) -> dict[str, Any]:
    plan = mafft_install_plan(args.method)
    if plan.get("installed") or not args.execute:
        return plan
    command = plan.get("command")
    if not command:
        return plan
    if "&&" in command:
        shell_command = " ".join(command)
        result = subprocess.run(shell_command, shell=True, text=True)
    else:
        result = subprocess.run(command, text=True)
    if result.returncode != 0:
        raise ValueError(f"MAFFT install command failed with exit code {result.returncode}")
    return mafft_install_plan(args.method)


def mafft_command(args: argparse.Namespace) -> list[str]:
    binary = shutil.which(args.mafft_bin)
    if not binary:
        plan = mafft_install_plan("auto")
        hint = plan.get("command")
        raise ValueError(f"MAFFT binary not found: {args.mafft_bin}. Suggested install: {hint}")
    command = [binary]
    if args.thread:
        command.extend(["--thread", str(args.thread)])
    if args.adjust_direction:
        command.append("--adjustdirectionaccurately")
    if args.mode == "localpair":
        command.extend(["--localpair", "--maxiterate", str(args.maxiterate)])
    elif args.mode == "globalpair":
        command.extend(["--globalpair", "--maxiterate", str(args.maxiterate)])
    else:
        command.append("--auto")
    command.append(str(args.input))
    return command


def run_mafft(args: argparse.Namespace) -> dict[str, Any]:
    command = mafft_command(args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if args.log:
        args.log.write_text(result.stderr, encoding="utf-8")
    if result.returncode != 0:
        raise ValueError(f"MAFFT failed with exit code {result.returncode}: {result.stderr[-1000:]}")
    args.output.write_text(result.stdout, encoding="utf-8")
    records, mapping = normalize_records(read_fasta(args.output))
    report = alignment_report(
        records,
        reference_id=args.reference_id,
        max_gap_fraction=args.max_gap_fraction,
        max_n_fraction=args.max_n_fraction,
        min_ungapped_length_ratio=args.min_ungapped_length_ratio,
        max_distance_from_reference=args.max_distance_from_reference,
    )
    if args.report:
        write_json(args.report, {"command": command, "id_mapping": mapping, "report": report})
    return {
        "command": command,
        "output": str(args.output),
        "report": report,
    }


def run_repair_fasta(args: argparse.Namespace) -> dict[str, Any]:
    records, mapping = normalize_records(read_fasta(args.input), replace_invalid=True)
    report = alignment_report(
        records,
        reference_id=args.reference_id,
        max_gap_fraction=args.max_gap_fraction,
        max_n_fraction=args.max_n_fraction,
        min_ungapped_length_ratio=args.min_ungapped_length_ratio,
        max_distance_from_reference=args.max_distance_from_reference,
    )
    drop_reasons = set(args.drop_reason or [])
    repaired, repair = repair_records(
        records,
        report,
        drop_abnormal=args.drop_abnormal,
        drop_reasons=drop_reasons,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(repaired, args.output)
    payload = {
        "input": str(args.input),
        "output": str(args.output),
        "id_mapping": mapping,
        "pre_repair_report": report,
        "repair": repair,
    }
    if args.report:
        write_json(args.report, payload)
    return payload


def run_check_alignment(args: argparse.Namespace) -> dict[str, Any]:
    records, mapping = normalize_records(read_fasta(args.input), replace_invalid=True)
    report = alignment_report(
        records,
        reference_id=args.reference_id,
        max_gap_fraction=args.max_gap_fraction,
        max_n_fraction=args.max_n_fraction,
        min_ungapped_length_ratio=args.min_ungapped_length_ratio,
        max_distance_from_reference=args.max_distance_from_reference,
    )
    payload = {"input": str(args.input), "id_mapping": mapping, "report": report}
    if args.report:
        write_json(args.report, payload)
    if args.fail_on_abnormal and not report["ok"]:
        raise ValueError(
            f"Alignment QC failed: aligned={report['aligned']} abnormal_count={report['abnormal_count']}"
        )
    return payload


def run_pipeline(args: argparse.Namespace) -> dict[str, Any]:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw_path = args.out_dir / "raw.fasta"
    raw_manifest = None
    if args.input:
        shutil.copyfile(args.input, raw_path)
        raw_manifest = {"source": "input", "input": str(args.input), "output": str(raw_path)}
    else:
        download_args = argparse.Namespace(
            accession=args.accession,
            accessions_file=args.accessions_file,
            query=args.query,
            db=args.db,
            max_records=args.max_records,
            email=args.email,
            api_key=args.api_key,
            output=raw_path,
            manifest=args.out_dir / "ncbi_manifest.json",
        )
        raw_manifest = run_download_ncbi(download_args)

    repaired_raw_path = args.out_dir / "raw.normalized.fasta"
    raw_repair = run_repair_fasta(
        argparse.Namespace(
            input=raw_path,
            output=repaired_raw_path,
            report=args.out_dir / "raw_repair_report.json",
            reference_id=None,
            max_gap_fraction=0.95,
            max_n_fraction=args.max_n_fraction,
            min_ungapped_length_ratio=args.min_ungapped_length_ratio,
            max_distance_from_reference=None,
            drop_abnormal=False,
            drop_reason=[],
        )
    )

    aligned_path = args.out_dir / "aligned.mafft.fasta"
    mafft_result = run_mafft(
        argparse.Namespace(
            input=repaired_raw_path,
            output=aligned_path,
            log=args.out_dir / "mafft.log",
            report=args.out_dir / "mafft_alignment_report.json",
            mafft_bin=args.mafft_bin,
            mode=args.mafft_mode,
            maxiterate=args.maxiterate,
            thread=args.thread,
            adjust_direction=args.adjust_direction,
            reference_id=args.reference_id,
            max_gap_fraction=args.max_gap_fraction,
            max_n_fraction=args.max_n_fraction,
            min_ungapped_length_ratio=args.min_ungapped_length_ratio,
            max_distance_from_reference=args.max_distance_from_reference,
        )
    )

    final_path = args.out_dir / "aligned.repaired.fasta"
    final_repair = run_repair_fasta(
        argparse.Namespace(
            input=aligned_path,
            output=final_path,
            report=args.out_dir / "final_repair_report.json",
            reference_id=args.reference_id,
            max_gap_fraction=args.max_gap_fraction,
            max_n_fraction=args.max_n_fraction,
            min_ungapped_length_ratio=args.min_ungapped_length_ratio,
            max_distance_from_reference=args.max_distance_from_reference,
            drop_abnormal=args.drop_abnormal,
            drop_reason=args.drop_reason,
        )
    )
    final_check = run_check_alignment(
        argparse.Namespace(
            input=final_path,
            report=args.out_dir / "final_alignment_report.json",
            reference_id=args.reference_id,
            max_gap_fraction=args.max_gap_fraction,
            max_n_fraction=args.max_n_fraction,
            min_ungapped_length_ratio=args.min_ungapped_length_ratio,
            max_distance_from_reference=args.max_distance_from_reference,
            fail_on_abnormal=args.fail_on_abnormal,
        )
    )
    summary = {
        "raw": raw_manifest,
        "raw_repair": raw_repair,
        "mafft": mafft_result,
        "final_repair": final_repair,
        "final_check": final_check,
        "outputs": {
            "raw_fasta": str(raw_path),
            "normalized_raw_fasta": str(repaired_raw_path),
            "mafft_alignment": str(aligned_path),
            "final_alignment": str(final_path),
            "final_alignment_report": str(args.out_dir / "final_alignment_report.json"),
        },
    }
    write_json(args.out_dir / "pipeline_summary.json", summary)
    return summary


def print_json(value: Any) -> None:
    print(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True))


def add_qc_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--reference-id")
    parser.add_argument("--max-gap-fraction", type=float, default=0.5)
    parser.add_argument("--max-n-fraction", type=float, default=0.25)
    parser.add_argument("--min-ungapped-length-ratio", type=float, default=0.8)
    parser.add_argument("--max-distance-from-reference", type=float, default=0.35)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="NCBI + MAFFT viral genome preparation helper")
    sub = parser.add_subparsers(dest="command", required=True)

    install = sub.add_parser("install-mafft", help="Detect MAFFT and print or run an install command")
    install.add_argument("--method", choices=["auto", "brew", "mamba", "conda", "apt"], default="auto")
    install.add_argument("--execute", action="store_true")

    download = sub.add_parser("download-ncbi", help="Download FASTA records from NCBI E-utilities")
    download.add_argument("--accession", action="append")
    download.add_argument("--accessions-file", type=Path)
    download.add_argument("--query")
    download.add_argument("--db", default="nuccore")
    download.add_argument("--max-records", type=int, default=50)
    download.add_argument("--email", default=os.environ.get("NCBI_EMAIL"))
    download.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    download.add_argument("--output", type=Path, required=True)
    download.add_argument("--manifest", type=Path)

    repair = sub.add_parser("repair-fasta", help="Normalize IDs/sequences and optionally drop abnormal records")
    repair.add_argument("--input", type=Path, required=True)
    repair.add_argument("--output", type=Path, required=True)
    repair.add_argument("--report", type=Path)
    add_qc_args(repair)
    repair.add_argument("--drop-abnormal", action="store_true")
    repair.add_argument("--drop-reason", action="append")

    mafft = sub.add_parser("run-mafft", help="Run MAFFT and write an alignment QC report")
    mafft.add_argument("--input", type=Path, required=True)
    mafft.add_argument("--output", type=Path, required=True)
    mafft.add_argument("--log", type=Path)
    mafft.add_argument("--report", type=Path)
    mafft.add_argument("--mafft-bin", default="mafft")
    mafft.add_argument("--mode", choices=["auto", "localpair", "globalpair"], default="auto")
    mafft.add_argument("--maxiterate", type=int, default=1000)
    mafft.add_argument("--thread", type=int)
    mafft.add_argument("--adjust-direction", action="store_true")
    add_qc_args(mafft)

    check = sub.add_parser("check-alignment", help="Check aligned FASTA quality")
    check.add_argument("--input", type=Path, required=True)
    check.add_argument("--report", type=Path)
    add_qc_args(check)
    check.add_argument("--fail-on-abnormal", action="store_true")

    pipeline = sub.add_parser("pipeline", help="Download/copy, repair, MAFFT-align, QC, and repair")
    pipeline.add_argument("--input", type=Path)
    pipeline.add_argument("--accession", action="append")
    pipeline.add_argument("--accessions-file", type=Path)
    pipeline.add_argument("--query")
    pipeline.add_argument("--db", default="nuccore")
    pipeline.add_argument("--max-records", type=int, default=50)
    pipeline.add_argument("--email", default=os.environ.get("NCBI_EMAIL"))
    pipeline.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    pipeline.add_argument("--out-dir", type=Path, required=True)
    pipeline.add_argument("--mafft-bin", default="mafft")
    pipeline.add_argument("--mafft-mode", choices=["auto", "localpair", "globalpair"], default="auto")
    pipeline.add_argument("--maxiterate", type=int, default=1000)
    pipeline.add_argument("--thread", type=int)
    pipeline.add_argument("--adjust-direction", action="store_true")
    add_qc_args(pipeline)
    pipeline.add_argument("--drop-abnormal", action="store_true")
    pipeline.add_argument("--drop-reason", action="append")
    pipeline.add_argument("--fail-on-abnormal", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "install-mafft":
            print_json(run_install_mafft(args))
        elif args.command == "download-ncbi":
            print_json(run_download_ncbi(args))
        elif args.command == "repair-fasta":
            print_json(run_repair_fasta(args))
        elif args.command == "run-mafft":
            print_json(run_mafft(args))
        elif args.command == "check-alignment":
            print_json(run_check_alignment(args))
        elif args.command == "pipeline":
            print_json(run_pipeline(args))
        else:
            return 2
        return 0
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
