#!/usr/bin/env python3
"""Literature taxonomy and reference accession curation helper.

The helper intentionally stays dependency-free so an agent can run it in a
fresh workspace before submitting jobs to the VirusPrimerPro Agent API.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any


PUBMED_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DATE_RE = re.compile(r"^(\d{4})(?:[-/](\d{1,2})(?:[-/](\d{1,2}))?)?")


def load_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(value: Any, path: str | Path) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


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


def normalize_text(value: Any) -> str:
    return str(value or "").strip()


def normalize_key(value: Any) -> str:
    return normalize_text(value).casefold()


def parse_bool(value: Any) -> bool | None:
    text = normalize_key(value)
    if text in {"1", "true", "yes", "y", "complete", "full"}:
        return True
    if text in {"0", "false", "no", "n", "partial", "incomplete"}:
        return False
    return None


def parse_float(value: Any) -> float | None:
    text = normalize_text(value)
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def parse_int(value: Any) -> int | None:
    text = normalize_text(value)
    if not text:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def sortable_date(value: Any) -> tuple[int, int, int] | None:
    text = normalize_text(value)
    if not text:
        return None
    match = DATE_RE.match(text)
    if not match:
        return None
    year = int(match.group(1))
    month = int(match.group(2) or 1)
    day = int(match.group(3) or 1)
    return year, month, day


def sha256_text(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def extract_taxonomy(payload: dict[str, Any]) -> dict[str, Any]:
    if not isinstance(payload, dict):
        raise ValueError("taxonomy JSON must be an object")
    species = normalize_text(payload.get("species"))
    groups = payload.get("groups")
    if groups is None:
        groups = [
            {"name": str(name), "kind": "genotype", "seq_ids": seq_ids}
            for name, seq_ids in payload.items()
            if isinstance(seq_ids, list)
        ]
    if not isinstance(groups, list):
        raise ValueError("taxonomy groups must be a list")
    references = payload.get("references") or []
    if not isinstance(references, list):
        raise ValueError("taxonomy references must be a list")
    return {
        "species": species,
        "target_group": normalize_text(payload.get("target_group")),
        "groups": groups,
        "references": references,
    }


def group_accessions(group: dict[str, Any]) -> list[str]:
    values: list[str] = []
    for key in ("seq_ids", "accessions", "representative_accessions"):
        raw = group.get(key)
        if isinstance(raw, list):
            values.extend(normalize_text(item) for item in raw if normalize_text(item))
    return values


def validate_taxonomy_payload(payload: dict[str, Any]) -> dict[str, Any]:
    taxonomy = extract_taxonomy(payload)
    errors: list[str] = []
    warnings: list[str] = []
    groups_out: list[dict[str, Any]] = []

    if not taxonomy["species"]:
        errors.append("missing species")
    if not taxonomy["groups"]:
        errors.append("missing groups")

    seen_group_names: set[str] = set()
    accession_to_group: dict[str, str] = {}
    for index, group in enumerate(taxonomy["groups"], start=1):
        if not isinstance(group, dict):
            errors.append(f"group {index} is not an object")
            continue
        name = normalize_text(group.get("name"))
        kind = normalize_text(group.get("kind")) or "genotype"
        accessions = group_accessions(group)
        if not name:
            errors.append(f"group {index} missing name")
        elif normalize_key(name) in seen_group_names:
            errors.append(f"duplicate group name: {name}")
        else:
            seen_group_names.add(normalize_key(name))
        if not accessions:
            warnings.append(f"group {name or index} has no seq_ids/accessions")
        for accession in accessions:
            key = normalize_key(accession)
            if key in accession_to_group and accession_to_group[key] != name:
                errors.append(
                    f"accession {accession} appears in both {accession_to_group[key]} and {name}"
                )
            accession_to_group[key] = name
        groups_out.append(
            {
                "name": name,
                "kind": kind,
                "accession_count": len(accessions),
                "accessions": accessions,
            }
        )

    target = taxonomy["target_group"]
    if target and normalize_key(target) not in seen_group_names:
        errors.append(f"target_group {target!r} does not match any group name")

    refs_out = []
    for index, ref in enumerate(taxonomy["references"], start=1):
        if not isinstance(ref, dict):
            warnings.append(f"reference {index} is not an object")
            continue
        title = normalize_text(ref.get("title"))
        doi = normalize_text(ref.get("doi"))
        pmid = normalize_text(ref.get("pmid"))
        url = normalize_text(ref.get("url"))
        if not (title or doi or pmid or url):
            warnings.append(f"reference {index} has no title/doi/pmid/url")
        refs_out.append({"title": title, "doi": doi, "pmid": pmid, "url": url})
    if not refs_out:
        warnings.append("no literature/taxonomy references recorded")

    status = "pass" if not errors else "fail"
    return {
        "status": status,
        "species": taxonomy["species"],
        "target_group": target,
        "group_count": len(groups_out),
        "assigned_accession_count": len(accession_to_group),
        "groups": groups_out,
        "references": refs_out,
        "warnings": warnings,
        "errors": errors,
    }


def cmd_validate_taxonomy(args: argparse.Namespace) -> int:
    report = validate_taxonomy_payload(load_json(args.taxonomy_json))
    write_json(report, args.output)
    if args.fail_on_warning and report["warnings"]:
        return 2
    return 0 if report["status"] == "pass" else 1


def _field(row: dict[str, str], *names: str) -> str:
    lookup = {key.casefold(): value for key, value in row.items()}
    for name in names:
        value = lookup.get(name.casefold())
        if normalize_text(value):
            return normalize_text(value)
    return ""


def normalize_metadata_row(row: dict[str, str]) -> dict[str, Any]:
    accession = _field(row, "accession", "acc", "genbank_accession", "sequence_id", "id")
    sequence = _field(row, "sequence", "seq")
    length = parse_int(_field(row, "length", "sequence_length", "genome_length"))
    if length is None and sequence:
        length = len(sequence.replace("-", ""))
    n_fraction = parse_float(_field(row, "n_fraction", "ambiguous_fraction"))
    if n_fraction is None and sequence:
        ungapped = [base for base in sequence.upper() if base != "-"]
        n_fraction = (sum(1 for base in ungapped if base == "N") / len(ungapped)) if ungapped else 1.0
    sequence_hash = _field(row, "sequence_hash", "sha256")
    if not sequence_hash and sequence:
        sequence_hash = sha256_text(sequence.upper().replace(" ", "").replace("\n", ""))
    return {
        "accession": accession,
        "species": _field(row, "species", "organism"),
        "group": _field(row, "group", "genotype", "subtype", "clade"),
        "host": _field(row, "host"),
        "country": _field(row, "country", "geo_location", "region"),
        "collection_date": _field(row, "collection_date", "date", "isolation_date"),
        "length": length,
        "n_fraction": n_fraction,
        "is_complete": parse_bool(_field(row, "is_complete", "complete", "completeness")),
        "sequence_hash": sequence_hash,
        "source_title": _field(row, "source_title", "title"),
    }


def row_passes_filters(row: dict[str, Any], args: argparse.Namespace) -> tuple[bool, list[str]]:
    reasons: list[str] = []
    if not row["accession"]:
        reasons.append("missing_accession")
    if args.species and normalize_key(row["species"]) != normalize_key(args.species):
        reasons.append("species_mismatch")
    if args.host and normalize_key(row["host"]) != normalize_key(args.host):
        reasons.append("host_mismatch")
    if args.include_group and normalize_key(row["group"]) not in {normalize_key(g) for g in args.include_group}:
        reasons.append("group_not_requested")
    if args.min_length and (row["length"] is None or row["length"] < args.min_length):
        reasons.append("too_short")
    if args.max_n_fraction is not None and (
        row["n_fraction"] is None or row["n_fraction"] > args.max_n_fraction
    ):
        reasons.append("high_n_fraction")
    if args.require_complete and row["is_complete"] is not True:
        reasons.append("not_complete")
    row_date = sortable_date(row["collection_date"])
    if args.date_from and (row_date is None or row_date < sortable_date(args.date_from)):
        reasons.append("before_date_from")
    if args.date_to and (row_date is None or row_date > sortable_date(args.date_to)):
        reasons.append("after_date_to")
    return not reasons, reasons


def taxonomy_group_names(path: str | None) -> set[str]:
    if not path:
        return set()
    payload = extract_taxonomy(load_json(path))
    return {normalize_key(group.get("name")) for group in payload["groups"] if isinstance(group, dict)}


def cmd_curate_accessions(args: argparse.Namespace) -> int:
    rows = [normalize_metadata_row(row) for row in read_csv(args.metadata_csv)]
    known_groups = taxonomy_group_names(args.taxonomy_json)
    accepted: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []
    seen_accessions: set[str] = set()
    seen_hashes: set[str] = set()
    warnings: list[str] = []

    for row in rows:
        ok, reasons = row_passes_filters(row, args)
        if args.taxonomy_json and row["group"] and normalize_key(row["group"]) not in known_groups:
            reasons.append("group_not_in_taxonomy")
            ok = False
        acc_key = normalize_key(row["accession"])
        if acc_key and acc_key in seen_accessions:
            reasons.append("duplicate_accession")
            ok = False
        hash_key = normalize_key(row["sequence_hash"])
        if args.dedupe_by_sequence and hash_key and hash_key in seen_hashes:
            reasons.append("duplicate_sequence")
            ok = False
        if ok:
            seen_accessions.add(acc_key)
            if hash_key:
                seen_hashes.add(hash_key)
            accepted.append(row)
        else:
            rejected.append({**row, "reject_reasons": reasons})

    if args.min_per_group:
        counts: dict[str, int] = {}
        for row in accepted:
            counts[row["group"]] = counts.get(row["group"], 0) + 1
        for group in sorted({row["group"] for row in accepted if row["group"]}):
            if counts.get(group, 0) < args.min_per_group:
                warnings.append(f"group {group} has only {counts.get(group, 0)} accepted records")

    manifest = {
        "status": "pass" if accepted else "fail",
        "created_at_unix": int(time.time()),
        "source_metadata": str(args.metadata_csv),
        "taxonomy_json": str(args.taxonomy_json) if args.taxonomy_json else None,
        "filters": {
            "species": args.species,
            "host": args.host,
            "include_group": args.include_group,
            "min_length": args.min_length,
            "max_n_fraction": args.max_n_fraction,
            "require_complete": args.require_complete,
            "date_from": args.date_from,
            "date_to": args.date_to,
            "dedupe_by_sequence": args.dedupe_by_sequence,
        },
        "accepted_count": len(accepted),
        "rejected_count": len(rejected),
        "accepted": accepted,
        "rejected": rejected,
        "warnings": warnings,
    }
    write_json(manifest, args.output)
    if args.accepted_csv:
        write_csv(accepted, args.accepted_csv)
    if args.rejected_csv:
        write_csv(rejected, args.rejected_csv)
    return 0 if accepted else 1


def pubmed_url(endpoint: str, params: dict[str, str]) -> str:
    return f"{PUBMED_EUTILS}/{endpoint}?{urllib.parse.urlencode(params)}"


def fetch_url(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=60) as response:
        return response.read()


def cmd_search_literature(args: argparse.Namespace) -> int:
    query_parts = [f'"{args.species}"[Title/Abstract]']
    if args.extra_query:
        query_parts.append(f"({args.extra_query})")
    if args.require_genotype_terms:
        query_parts.append("(genotype OR subtype OR clade OR lineage OR phylogeny)")
    query = " AND ".join(query_parts)
    common_params = {}
    if args.email:
        common_params["email"] = args.email
    if args.api_key:
        common_params["api_key"] = args.api_key

    search_params = {
        "db": "pubmed",
        "term": query,
        "retmode": "json",
        "retmax": str(args.max_records),
        "sort": args.sort,
        **common_params,
    }
    search_payload = json.loads(fetch_url(pubmed_url("esearch.fcgi", search_params)).decode("utf-8"))
    pmids = search_payload.get("esearchresult", {}).get("idlist", [])
    records: list[dict[str, Any]] = []
    if pmids:
        fetch_params = {
            "db": "pubmed",
            "id": ",".join(pmids),
            "retmode": "xml",
            **common_params,
        }
        root = ET.fromstring(fetch_url(pubmed_url("efetch.fcgi", fetch_params)))
        for article in root.findall(".//PubmedArticle"):
            pmid = normalize_text(article.findtext(".//PMID"))
            title = " ".join("".join(article.findtext(".//ArticleTitle") or "").split())
            journal = normalize_text(article.findtext(".//Journal/Title"))
            year = normalize_text(article.findtext(".//PubDate/Year"))
            doi = ""
            for node in article.findall(".//ArticleId"):
                if node.attrib.get("IdType") == "doi":
                    doi = normalize_text(node.text)
                    break
            records.append({"pmid": pmid, "title": title, "journal": journal, "year": year, "doi": doi})

    output = {
        "query": query,
        "species": args.species,
        "count": len(records),
        "records": records,
        "selection_note": (
            "Review records manually; use primary taxonomy/genotype papers and public-health "
            "references before creating groups.json."
        ),
    }
    write_json(output, args.output)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Curate viral taxonomy evidence and reference accessions")
    sub = parser.add_subparsers(dest="command", required=True)

    validate = sub.add_parser("validate-taxonomy", help="Validate genotype/subtype taxonomy JSON")
    validate.add_argument("--taxonomy-json", required=True)
    validate.add_argument("--output", required=True)
    validate.add_argument("--fail-on-warning", action="store_true")
    validate.set_defaults(func=cmd_validate_taxonomy)

    curate = sub.add_parser("curate-accessions", help="Filter and manifest accession metadata")
    curate.add_argument("--metadata-csv", required=True)
    curate.add_argument("--taxonomy-json")
    curate.add_argument("--output", required=True)
    curate.add_argument("--accepted-csv")
    curate.add_argument("--rejected-csv")
    curate.add_argument("--species")
    curate.add_argument("--host")
    curate.add_argument("--include-group", action="append")
    curate.add_argument("--min-length", type=int, default=0)
    curate.add_argument("--max-n-fraction", type=float)
    curate.add_argument("--require-complete", action="store_true")
    curate.add_argument("--date-from")
    curate.add_argument("--date-to")
    curate.add_argument("--dedupe-by-sequence", action="store_true")
    curate.add_argument("--min-per-group", type=int, default=0)
    curate.set_defaults(func=cmd_curate_accessions)

    search = sub.add_parser("search-literature", help="Search PubMed for species genotype literature")
    search.add_argument("--species", required=True)
    search.add_argument("--extra-query")
    search.add_argument("--max-records", type=int, default=20)
    search.add_argument("--sort", choices=["relevance", "pub+date"], default="relevance")
    search.add_argument("--email")
    search.add_argument("--api-key")
    search.add_argument("--require-genotype-terms", action="store_true", default=True)
    search.add_argument("--output", required=True)
    search.set_defaults(func=cmd_search_literature)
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
