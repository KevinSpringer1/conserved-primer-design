#!/usr/bin/env python3
"""Small standard-library client for the VirusPrimerPro Agent API."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import mimetypes
import os
import re
import sys
import time
from pathlib import Path
from typing import Any
from urllib import error, request


DEFAULT_SCOPES = ["agent:runs:create", "agent:runs:read", "agent:artifacts:read"]
TERMINAL_STATUSES = {"succeeded", "failed", "aborted"}
ALLOWED_ALIGNMENT_BASES = set("ACGTRYSWKMBDHVN-.")
DISTANCE_BASES = set("ACGT")


class AgentApiError(RuntimeError):
    def __init__(self, status: int, message: str, body: bytes = b"") -> None:
        super().__init__(f"HTTP {status}: {message}")
        self.status = status
        self.body = body


def _json_dumps(value: Any) -> bytes:
    return json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode("utf-8")


def _json_loads(data: bytes) -> Any:
    if not data:
        return None
    return json.loads(data.decode("utf-8"))


def _load_json_value(value: str | None, file_path: str | None, default: Any = None) -> Any:
    if value and file_path:
        raise ValueError("Pass either inline JSON or a JSON file, not both")
    if file_path:
        return json.loads(Path(file_path).read_text(encoding="utf-8"))
    if value:
        return json.loads(value)
    return default


def _mime_type(path: Path) -> str:
    guessed = mimetypes.guess_type(path.name)[0]
    if guessed:
        return guessed
    if path.suffix.lower() in {".fa", ".fasta", ".fas", ".aln"}:
        return "text/x-fasta"
    return "application/octet-stream"


def _file_spec(field: str, path: Path) -> dict[str, Any]:
    stat = path.stat()
    return {
        "field": field,
        "name": path.name,
        "size_bytes": stat.st_size,
        "mime_type": _mime_type(path),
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


def write_fasta(records: list[dict[str, str]], path: str | Path) -> None:
    with Path(path).open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(f">{record['id']}\n")
            sequence = record["sequence"]
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def _primary_fasta_id(header: str) -> str:
    value = header.strip().split()[0] if header.strip() else ""
    if not value:
        raise ValueError("FASTA header contains no sequence ID")
    return value


def _sanitize_sequence_id(value: str) -> str:
    sanitized = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    sanitized = sanitized.strip("._-")
    if not sanitized:
        sanitized = "seq"
    if sanitized[0].isdigit():
        sanitized = f"seq_{sanitized}"
    return sanitized


def _normalize_sequence(raw: str, seq_id: str) -> str:
    sequence = raw.upper().replace("U", "T")
    invalid = sorted(set(sequence) - ALLOWED_ALIGNMENT_BASES)
    if invalid:
        raise ValueError(f"Sequence {seq_id} contains unsupported bases: {''.join(invalid)}")
    return sequence


def normalize_fasta_records(records: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    used: dict[str, int] = {}
    normalized = []
    mapping = []
    for record in records:
        original_header = record["header"]
        original_id = _primary_fasta_id(original_header)
        base_id = _sanitize_sequence_id(original_id)
        count = used.get(base_id, 0) + 1
        used[base_id] = count
        normalized_id = base_id if count == 1 else f"{base_id}_{count}"
        sequence = _normalize_sequence(record["sequence"], original_id)
        normalized.append(
            {
                "id": normalized_id,
                "original_id": original_id,
                "original_header": original_header,
                "sequence": sequence,
            }
        )
        mapping.append(
            {
                "original_header": original_header,
                "original_id": original_id,
                "normalized_id": normalized_id,
            }
        )
    return normalized, mapping


def validate_aligned_records(records: list[dict[str, str]]) -> int:
    if len(records) < 2:
        raise ValueError("At least two aligned sequences are required to build a phylogenetic tree")
    lengths = {len(record["sequence"]) for record in records}
    if len(lengths) != 1:
        rendered = ", ".join(
            f"{record['id']}={len(record['sequence'])}" for record in records[:10]
        )
        raise ValueError(f"MSA sequences must have equal length; observed {rendered}")
    length = lengths.pop()
    if length == 0:
        raise ValueError("MSA sequences are empty")
    return length


def _lookup_sequence_id(raw_id: str, id_lookup: dict[str, str]) -> str:
    if raw_id in id_lookup:
        return id_lookup[raw_id]
    sanitized = _sanitize_sequence_id(raw_id)
    if sanitized in id_lookup:
        return id_lookup[sanitized]
    raise ValueError(f"Group references unknown sequence ID: {raw_id}")


def _load_group_payload(path: str | Path | None) -> dict[str, Any] | None:
    if path is None:
        return None
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("groups file must be a JSON object")
    return payload


def normalize_groups(
    group_payload: dict[str, Any] | None,
    records: list[dict[str, str]],
    target_group: str | None = None,
    allow_ungrouped: bool = False,
    allow_unassigned: bool = False,
) -> tuple[list[dict[str, Any]], str, list[str], dict[str, Any] | None]:
    id_lookup: dict[str, str] = {}
    for record in records:
        id_lookup[record["id"]] = record["id"]
        id_lookup[record["original_id"]] = record["id"]
        id_lookup[_sanitize_sequence_id(record["original_id"])] = record["id"]

    if group_payload is None:
        if not allow_ungrouped:
            raise ValueError(
                "PhyloGuide preparation requires genotype/background groups. "
                "Pass --groups-file, or --allow-ungrouped for smoke tests only."
            )
        group_payload = {
            "target_group": "All",
            "groups": [{"name": "All", "kind": "genotype", "seq_ids": [r["id"] for r in records]}],
        }

    raw_groups = group_payload.get("groups")
    if raw_groups is None:
        raw_groups = [
            {"name": str(name), "kind": "genotype", "seq_ids": seq_ids}
            for name, seq_ids in group_payload.items()
            if isinstance(seq_ids, list)
        ]
    if not isinstance(raw_groups, list) or not raw_groups:
        raise ValueError("groups file must contain a non-empty groups array or name -> seq_ids mapping")

    normalized_groups = []
    assigned: set[str] = set()
    for raw_group in raw_groups:
        if not isinstance(raw_group, dict):
            raise ValueError("Each group must be an object")
        name = str(raw_group.get("name", "")).strip()
        if not name:
            raise ValueError("Each group requires a non-empty name")
        kind = str(raw_group.get("kind", "genotype")).strip() or "genotype"
        raw_seq_ids = raw_group.get("seq_ids", [])
        if not isinstance(raw_seq_ids, list) or not raw_seq_ids:
            raise ValueError(f"Group {name} requires a non-empty seq_ids array")
        seq_ids = []
        for raw_id in raw_seq_ids:
            normalized_id = _lookup_sequence_id(str(raw_id), id_lookup)
            if normalized_id not in seq_ids:
                seq_ids.append(normalized_id)
                assigned.add(normalized_id)
        normalized_groups.append({"name": name, "kind": kind, "seq_ids": seq_ids})

    all_ids = {record["id"] for record in records}
    unassigned = sorted(all_ids - assigned)
    if unassigned and not allow_unassigned:
        raise ValueError(
            "Groups do not assign every MSA sequence. Missing: " + ", ".join(unassigned[:20])
        )

    resolved_target = target_group or str(group_payload.get("target_group", "")).strip()
    if not resolved_target:
        resolved_target = normalized_groups[0]["name"]
    if resolved_target not in {group["name"] for group in normalized_groups}:
        raise ValueError(f"target_group {resolved_target!r} is not present in groups")
    return normalized_groups, resolved_target, unassigned, group_payload


def pairwise_p_distance(left: str, right: str) -> dict[str, Any]:
    comparable = 0
    differences = 0
    for a, b in zip(left, right):
        if a in DISTANCE_BASES and b in DISTANCE_BASES:
            comparable += 1
            if a != b:
                differences += 1
    if comparable == 0:
        raise ValueError("At least one sequence pair has no comparable A/C/G/T sites")
    return {
        "distance": differences / comparable,
        "differences": differences,
        "comparable_sites": comparable,
    }


def compute_distance_outputs(
    records: list[dict[str, str]],
    reference_id: str | None,
    groups: list[dict[str, Any]],
) -> tuple[dict[str, Any], dict[str, Any], str]:
    ids = [record["id"] for record in records]
    record_by_id = {record["id"]: record for record in records}
    resolved_reference = reference_id or ids[0]
    if resolved_reference not in record_by_id:
        id_lookup = {record["original_id"]: record["id"] for record in records}
        id_lookup.update({record["id"]: record["id"] for record in records})
        resolved_reference = _lookup_sequence_id(resolved_reference, id_lookup)

    group_by_id: dict[str, list[str]] = {}
    for group in groups:
        for seq_id in group["seq_ids"]:
            group_by_id.setdefault(seq_id, []).append(group["name"])

    matrix: dict[str, dict[str, float]] = {seq_id: {} for seq_id in ids}
    pair_details = []
    reference_distances = []
    for i, left_id in enumerate(ids):
        for j, right_id in enumerate(ids):
            if j < i:
                matrix[left_id][right_id] = matrix[right_id][left_id]
                continue
            if left_id == right_id:
                matrix[left_id][right_id] = 0.0
                continue
            detail = pairwise_p_distance(
                record_by_id[left_id]["sequence"],
                record_by_id[right_id]["sequence"],
            )
            distance = detail["distance"]
            matrix[left_id][right_id] = distance
            matrix[right_id][left_id] = distance
            pair_details.append(
                {
                    "left": left_id,
                    "right": right_id,
                    **detail,
                }
            )

    for seq_id in ids:
        if seq_id == resolved_reference:
            continue
        detail = pairwise_p_distance(
            record_by_id[resolved_reference]["sequence"],
            record_by_id[seq_id]["sequence"],
        )
        reference_distances.append(
            {
                "reference_id": resolved_reference,
                "seq_id": seq_id,
                "groups": group_by_id.get(seq_id, []),
                **detail,
            }
        )

    return (
        {
            "distance_model": "pairwise_p_distance_acgt",
            "ids": ids,
            "matrix": matrix,
            "pairs": pair_details,
        },
        {
            "reference_id": resolved_reference,
            "distances": reference_distances,
        },
        resolved_reference,
    )


def _newick_length(value: float) -> str:
    return f"{max(0.0, value):.8f}".rstrip("0").rstrip(".") or "0"


def build_neighbor_joining_tree(distance_matrix: dict[str, dict[str, float]]) -> str:
    active = list(distance_matrix.keys())
    if len(active) < 2:
        raise ValueError("Neighbor-joining requires at least two sequences")
    distances = {
        left: {right: float(distance_matrix[left][right]) for right in active}
        for left in active
    }
    labels = {seq_id: seq_id for seq_id in active}
    next_internal = 1

    while len(active) > 2:
        n = len(active)
        row_sums = {i: sum(distances[i][k] for k in active if k != i) for i in active}
        best_pair: tuple[str, str] | None = None
        best_score: float | None = None
        for idx, i in enumerate(active):
            for j in active[idx + 1 :]:
                score = (n - 2) * distances[i][j] - row_sums[i] - row_sums[j]
                if best_score is None or score < best_score:
                    best_score = score
                    best_pair = (i, j)
        if best_pair is None:
            raise ValueError("Failed to choose a neighbor-joining pair")
        i, j = best_pair
        delta = (row_sums[i] - row_sums[j]) / (n - 2)
        limb_i = 0.5 * distances[i][j] + 0.5 * delta
        limb_j = distances[i][j] - limb_i
        new_id = f"__node{next_internal}"
        next_internal += 1
        labels[new_id] = f"({labels[i]}:{_newick_length(limb_i)},{labels[j]}:{_newick_length(limb_j)})"

        distances[new_id] = {}
        for k in active:
            if k in {i, j}:
                continue
            new_distance = (distances[i][k] + distances[j][k] - distances[i][j]) / 2.0
            distances[new_id][k] = new_distance
            distances[k][new_id] = new_distance
        distances[new_id][new_id] = 0.0

        active = [k for k in active if k not in {i, j}]
        active.append(new_id)
        for key in list(distances):
            if key in {i, j}:
                distances.pop(key, None)
                continue
            distances[key].pop(i, None)
            distances[key].pop(j, None)

    left, right = active
    final_distance = distances[left][right]
    return f"({labels[left]}:{_newick_length(final_distance / 2.0)},{labels[right]}:{_newick_length(final_distance / 2.0)});"


def prepare_phylo_inputs(
    msa_path: str | Path,
    output_dir: str | Path,
    groups_file: str | Path | None = None,
    species: str | None = None,
    reference_id: str | None = None,
    reference_fasta: str | Path | None = None,
    target_group: str | None = None,
    citations: list[str] | None = None,
    literature_note: str | None = None,
    allow_ungrouped: bool = False,
    allow_unassigned: bool = False,
) -> dict[str, Any]:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    records, id_mapping = normalize_fasta_records(read_fasta(msa_path))
    alignment_length = validate_aligned_records(records)

    if reference_fasta:
        ref_records, ref_mapping = normalize_fasta_records(read_fasta(reference_fasta))
        if len(ref_records) != 1:
            raise ValueError("--reference-fasta must contain exactly one aligned sequence")
        reference_record = ref_records[0]
        if len(reference_record["sequence"]) != alignment_length:
            raise ValueError("--reference-fasta must already be aligned to the MSA length")
        existing = {record["id"]: record for record in records}
        if reference_record["id"] in existing:
            if existing[reference_record["id"]]["sequence"] != reference_record["sequence"]:
                raise ValueError("reference sequence ID already exists in MSA with different bases")
        else:
            records.append(reference_record)
            id_mapping.extend(ref_mapping)
            alignment_length = validate_aligned_records(records)
        reference_id = reference_id or reference_record["id"]

    group_payload = _load_group_payload(groups_file)
    groups, resolved_target, unassigned, raw_group_payload = normalize_groups(
        group_payload,
        records,
        target_group=target_group,
        allow_ungrouped=allow_ungrouped,
        allow_unassigned=allow_unassigned,
    )
    distance_matrix, reference_distances, resolved_reference = compute_distance_outputs(
        records,
        reference_id,
        groups,
    )
    tree = build_neighbor_joining_tree(distance_matrix["matrix"])

    normalized_msa_path = out / "aligned.normalized.fasta"
    tree_path = out / "tree.newick"
    annotation_path = out / "annotation.json"
    id_mapping_path = out / "id_mapping.json"
    distance_matrix_path = out / "distance_matrix.json"
    reference_distances_path = out / "reference_distances.json"
    report_path = out / "prepare_phylo_report.json"

    annotation = {
        "schema_version": 1,
        "id_mapping": {
            "rule": "normalized_primary_fasta_id",
            "matched_count": len(records),
            "missing_in_tree_count": 0,
            "extra_in_tree_count": 0,
        },
        "groups": groups,
        "target_group": resolved_target,
    }
    report = {
        "species": species,
        "method": "distance_nj",
        "distance_model": "pairwise p-distance over A/C/G/T sites; gaps and ambiguous bases ignored per pair",
        "reference_id": resolved_reference,
        "sequence_count": len(records),
        "alignment_length": alignment_length,
        "target_group": resolved_target,
        "unassigned_seq_ids": unassigned,
        "citations": citations or [],
        "literature_note": literature_note,
        "group_source": raw_group_payload,
        "outputs": {
            "msa": str(normalized_msa_path),
            "tree": str(tree_path),
            "annotation": str(annotation_path),
            "id_mapping": str(id_mapping_path),
            "distance_matrix": str(distance_matrix_path),
            "reference_distances": str(reference_distances_path),
        },
    }

    write_fasta(records, normalized_msa_path)
    tree_path.write_text(tree + "\n", encoding="utf-8")
    annotation_path.write_text(json.dumps(annotation, ensure_ascii=False, indent=2), encoding="utf-8")
    id_mapping_path.write_text(json.dumps(id_mapping, ensure_ascii=False, indent=2), encoding="utf-8")
    distance_matrix_path.write_text(
        json.dumps(distance_matrix, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    reference_distances_path.write_text(
        json.dumps(reference_distances, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    return {
        "msa": str(normalized_msa_path),
        "tree": str(tree_path),
        "annotation": str(annotation_path),
        "id_mapping": str(id_mapping_path),
        "distance_matrix": str(distance_matrix_path),
        "reference_distances": str(reference_distances_path),
        "report": str(report_path),
        "sequence_count": len(records),
        "alignment_length": alignment_length,
        "reference_id": resolved_reference,
        "target_group": resolved_target,
        "groups": groups,
        "unassigned_seq_ids": unassigned,
    }


class VirusPrimerProClient:
    def __init__(
        self,
        base_url: str,
        api_key: str | None = None,
        admin_token: str | None = None,
        timeout: float = 60.0,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.api_key = api_key
        self.admin_token = admin_token
        self.timeout = timeout

    @classmethod
    def from_env(cls) -> "VirusPrimerProClient":
        base_url = os.environ.get("VPP_AGENT_BASE_URL", "http://127.0.0.1:3006")
        return cls(
            base_url=base_url,
            api_key=os.environ.get("VPP_AGENT_API_KEY"),
            admin_token=os.environ.get("VPP_AGENT_ADMIN_TOKEN"),
        )

    def submit_key_application(
        self,
        email: str,
        use_case: str,
        contact_name: str | None = None,
        organization: str | None = None,
        requested_profile: str = "standard",
        expected_monthly_runs: int | None = None,
    ) -> dict[str, Any]:
        payload = {
            "email": email,
            "use_case": use_case,
            "requested_profile": requested_profile,
        }
        if contact_name:
            payload["contact_name"] = contact_name
        if organization:
            payload["organization"] = organization
        if expected_monthly_runs is not None:
            payload["expected_monthly_runs"] = expected_monthly_runs
        return self._request_json("POST", "/api/v1/key-applications", json_body=payload)

    def issue_api_key(
        self,
        application_id: str,
        client_name: str | None = None,
        label: str | None = None,
        allowed_profiles: list[str] | None = None,
        scopes: list[str] | None = None,
        valid_for_days: int | None = None,
        admin_note: str | None = None,
    ) -> dict[str, Any]:
        payload: dict[str, Any] = {"application_id": application_id}
        if client_name:
            payload["client_name"] = client_name
        if label:
            payload["label"] = label
        if allowed_profiles:
            payload["allowed_profiles"] = allowed_profiles
        if scopes:
            payload["scopes"] = scopes
        if valid_for_days:
            payload["valid_for_days"] = valid_for_days
        if admin_note:
            payload["admin_note"] = admin_note
        return self._request_json(
            "POST",
            "/api/v1/admin/api-keys",
            json_body=payload,
            admin=True,
        )

    def create_run(
        self,
        mode: str,
        files: list[dict[str, Any]],
        profile: str = "standard",
        config: dict[str, Any] | None = None,
        annotation: dict[str, Any] | None = None,
        metadata: dict[str, Any] | None = None,
        idempotency_key: str | None = None,
    ) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "mode": mode,
            "profile": profile,
            "files": files,
        }
        if config is not None:
            payload["config"] = config
        if annotation is not None:
            payload["annotation"] = annotation
        if metadata is not None:
            payload["metadata"] = metadata
        headers = {}
        if idempotency_key:
            headers["Idempotency-Key"] = idempotency_key
            payload["idempotency_key"] = idempotency_key
        return self._request_json(
            "POST",
            "/api/v1/agent/runs",
            json_body=payload,
            headers=headers,
            auth=True,
        )

    def upload_run_part(
        self,
        run_id: str,
        file_field: str,
        part_no: int,
        chunk: bytes,
        offset: int,
        total_parts: int,
    ) -> dict[str, Any]:
        checksum = hashlib.sha256(chunk).hexdigest()
        return self._request_json(
            "PUT",
            f"/api/v1/agent/runs/{run_id}/files/{file_field}/parts/{part_no}",
            data=chunk,
            headers={
                "Content-Type": "application/octet-stream",
                "X-Chunk-Checksum-Sha256": checksum,
                "X-Chunk-Size": str(len(chunk)),
                "X-Chunk-Offset": str(offset),
                "X-Total-Parts": str(total_parts),
            },
            auth=True,
        )

    def upload_file(
        self,
        run_id: str,
        file_field: str,
        path: str | Path,
        chunk_size: int,
    ) -> list[dict[str, Any]]:
        file_path = Path(path)
        size = file_path.stat().st_size
        if size == 0:
            raise ValueError(f"Cannot upload empty file: {file_path}")
        chunk_size = max(1, int(chunk_size))
        total_parts = math.ceil(size / chunk_size)
        responses = []
        with file_path.open("rb") as handle:
            for part_no in range(total_parts):
                offset = part_no * chunk_size
                chunk = handle.read(chunk_size)
                responses.append(
                    self.upload_run_part(run_id, file_field, part_no, chunk, offset, total_parts)
                )
        return responses

    def start_run(self, run_id: str) -> dict[str, Any]:
        return self._request_json("POST", f"/api/v1/agent/runs/{run_id}/start", auth=True)

    def abort_run(self, run_id: str) -> dict[str, Any]:
        return self._request_json("DELETE", f"/api/v1/agent/runs/{run_id}", auth=True)

    def get_status(self, run_id: str) -> dict[str, Any]:
        return self._request_json("GET", f"/api/v1/agent/runs/{run_id}", auth=True)

    def get_upload_status(self, run_id: str) -> dict[str, Any]:
        return self._request_json("GET", f"/api/v1/agent/runs/{run_id}/upload", auth=True)

    def get_result(self, run_id: str) -> dict[str, Any]:
        return self._request_json("GET", f"/api/v1/agent/runs/{run_id}/result", auth=True)

    def list_artifacts(self, run_id: str) -> dict[str, Any]:
        return self._request_json("GET", f"/api/v1/agent/runs/{run_id}/artifacts", auth=True)

    def download_artifact(self, run_id: str, artifact_id: str, output_dir: str | Path) -> Path:
        output_root = Path(output_dir)
        output_root.mkdir(parents=True, exist_ok=True)
        body, headers = self._request_bytes(
            "GET",
            f"/api/v1/agent/runs/{run_id}/artifacts/{artifact_id}",
            auth=True,
        )
        filename = _filename_from_content_disposition(headers.get("Content-Disposition"))
        if not filename:
            filename = f"{artifact_id}.bin"
        output_path = output_root / filename
        output_path.write_bytes(body)
        return output_path

    def wait_for_terminal(
        self,
        run_id: str,
        poll_interval: float = 30.0,
        timeout_seconds: float | None = None,
        stream: Any = sys.stderr,
    ) -> dict[str, Any]:
        started = time.monotonic()
        while True:
            status = self.get_status(run_id)
            state = status.get("status")
            message = status.get("message", "")
            print(f"run_id={run_id} status={state} message={message}", file=stream)
            if state in TERMINAL_STATUSES:
                return status
            if timeout_seconds is not None and time.monotonic() - started > timeout_seconds:
                raise TimeoutError(f"Timed out waiting for run {run_id}; last status={state}")
            time.sleep(max(1.0, poll_interval))

    def submit_primer_site_run(
        self,
        msa_path: str | Path,
        config: dict[str, Any] | None = None,
        profile: str = "standard",
        idempotency_key: str | None = None,
        wait: bool = True,
        poll_interval: float = 30.0,
        timeout_seconds: float | None = None,
    ) -> dict[str, Any]:
        msa = Path(msa_path)
        config = config or {"mode": "primer_site"}
        created = self.create_run(
            mode="primer_site",
            profile=profile,
            config=config,
            files=[_file_spec("msa_file", msa)],
            idempotency_key=idempotency_key,
        )
        self.upload_file(created["run_id"], "msa_file", msa, created["chunk_size_bytes"])
        started = self.start_run(created["run_id"])
        response: dict[str, Any] = {"created": created, "started": started}
        if wait:
            status = self.wait_for_terminal(
                created["run_id"],
                poll_interval=poll_interval,
                timeout_seconds=timeout_seconds,
            )
            response["status"] = status
            response["result"] = self.get_result(created["run_id"])
            response["artifacts"] = self.list_artifacts(created["run_id"])
        return response

    def _url(self, path: str) -> str:
        if self.base_url.endswith("/api/v1") and path.startswith("/api/v1/"):
            return self.base_url + path[len("/api/v1") :]
        return self.base_url + path

    def _auth_headers(self, auth: bool = False, admin: bool = False) -> dict[str, str]:
        headers: dict[str, str] = {}
        if auth:
            if not self.api_key:
                raise ValueError("Missing API key. Set VPP_AGENT_API_KEY or pass --api-key.")
            headers["Authorization"] = f"Bearer {self.api_key}"
        if admin:
            if not self.admin_token:
                raise ValueError("Missing admin token. Set VPP_AGENT_ADMIN_TOKEN or pass --admin-token.")
            headers["X-Agent-Admin-Token"] = self.admin_token
        return headers

    def _request_json(
        self,
        method: str,
        path: str,
        json_body: Any | None = None,
        data: bytes | None = None,
        headers: dict[str, str] | None = None,
        auth: bool = False,
        admin: bool = False,
    ) -> dict[str, Any]:
        body, _headers = self._request_bytes(
            method,
            path,
            json_body=json_body,
            data=data,
            headers=headers,
            auth=auth,
            admin=admin,
        )
        parsed = _json_loads(body)
        if not isinstance(parsed, dict):
            raise AgentApiError(200, f"Expected JSON object, got {type(parsed).__name__}", body)
        return parsed

    def _request_bytes(
        self,
        method: str,
        path: str,
        json_body: Any | None = None,
        data: bytes | None = None,
        headers: dict[str, str] | None = None,
        auth: bool = False,
        admin: bool = False,
    ) -> tuple[bytes, dict[str, str]]:
        final_headers = self._auth_headers(auth=auth, admin=admin)
        if headers:
            final_headers.update(headers)
        if json_body is not None:
            data = _json_dumps(json_body)
            final_headers.setdefault("Content-Type", "application/json")
        req = request.Request(
            self._url(path),
            data=data,
            method=method,
            headers=final_headers,
        )
        try:
            with request.urlopen(req, timeout=self.timeout) as response:
                return response.read(), dict(response.headers.items())
        except error.HTTPError as exc:
            body = exc.read()
            message = _error_message(body) or exc.reason
            raise AgentApiError(exc.code, message, body) from exc


def _error_message(body: bytes) -> str | None:
    try:
        parsed = _json_loads(body)
    except Exception:
        return body.decode("utf-8", errors="replace") if body else None
    if isinstance(parsed, dict):
        value = parsed.get("error") or parsed.get("message")
        if isinstance(value, str):
            return value
    return None


def _filename_from_content_disposition(value: str | None) -> str | None:
    if not value:
        return None
    for part in value.split(";"):
        part = part.strip()
        if part.startswith("filename="):
            return part.split("=", 1)[1].strip().strip('"')
    return None


def _client_from_args(args: argparse.Namespace) -> VirusPrimerProClient:
    api_key = args.api_key
    if not api_key and args.api_key_env:
        api_key = os.environ.get(args.api_key_env)
    return VirusPrimerProClient(
        base_url=args.base_url,
        api_key=api_key,
        admin_token=args.admin_token or os.environ.get("VPP_AGENT_ADMIN_TOKEN"),
        timeout=args.request_timeout,
    )


def _print_json(value: Any) -> None:
    print(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True))


def _download_available(client: VirusPrimerProClient, run_id: str, output_dir: Path) -> list[str]:
    manifest = client.list_artifacts(run_id)
    downloaded = []
    for artifact in manifest.get("artifacts", []):
        if artifact.get("available"):
            downloaded.append(str(client.download_artifact(run_id, artifact["id"], output_dir)))
    (output_dir / "artifacts.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return downloaded


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="VirusPrimerPro Agent API helper")
    parser.add_argument("--base-url", default=os.environ.get("VPP_AGENT_BASE_URL", "http://127.0.0.1:3006"))
    parser.add_argument("--api-key", default=None)
    parser.add_argument("--api-key-env", default="VPP_AGENT_API_KEY")
    parser.add_argument("--admin-token", default=None)
    parser.add_argument("--request-timeout", type=float, default=60.0)
    sub = parser.add_subparsers(dest="command", required=True)

    apply_key = sub.add_parser("apply-key", help="Submit an API key application")
    apply_key.add_argument("--email", required=True)
    apply_key.add_argument("--use-case", required=True)
    apply_key.add_argument("--contact-name")
    apply_key.add_argument("--organization")
    apply_key.add_argument("--requested-profile", default="standard")
    apply_key.add_argument("--expected-monthly-runs", type=int)

    issue = sub.add_parser("issue-key", help="Admin: issue an API key for an approved application")
    issue.add_argument("--application-id", required=True)
    issue.add_argument("--client-name")
    issue.add_argument("--label")
    issue.add_argument("--allowed-profile", action="append", dest="allowed_profiles")
    issue.add_argument("--scope", action="append", dest="scopes")
    issue.add_argument("--valid-for-days", type=int)
    issue.add_argument("--admin-note")

    prepare_phylo = sub.add_parser(
        "prepare-phylo",
        help="Prepare normalized MSA, distance tree, and annotation for phylo_guide",
    )
    prepare_phylo.add_argument("--msa", type=Path, required=True)
    prepare_phylo.add_argument("--out-dir", type=Path, required=True)
    prepare_phylo.add_argument("--groups-file", type=Path)
    prepare_phylo.add_argument("--species")
    prepare_phylo.add_argument("--reference-id")
    prepare_phylo.add_argument("--reference-fasta", type=Path)
    prepare_phylo.add_argument("--target-group")
    prepare_phylo.add_argument("--citation", action="append", dest="citations")
    prepare_phylo.add_argument("--literature-note")
    prepare_phylo.add_argument(
        "--allow-ungrouped",
        action="store_true",
        help="Generate one All group when no groups file is available; use only for smoke tests",
    )
    prepare_phylo.add_argument(
        "--allow-unassigned",
        action="store_true",
        help="Allow MSA sequences that are not assigned to any group",
    )

    submit = sub.add_parser("submit", help="Create, upload, start, and optionally wait for a run")
    submit.add_argument("--mode", default="primer_site", choices=["conserved_region", "primer_site", "phylo_guide"])
    submit.add_argument("--profile", default="standard")
    submit.add_argument("--msa", type=Path)
    submit.add_argument("--tree", type=Path)
    submit.add_argument("--genbank", type=Path)
    submit.add_argument("--config-json")
    submit.add_argument("--config-file")
    submit.add_argument("--annotation-json")
    submit.add_argument("--annotation-file")
    submit.add_argument("--metadata-json")
    submit.add_argument("--metadata-file")
    submit.add_argument("--idempotency-key")
    submit.add_argument("--wait", action="store_true")
    submit.add_argument("--poll-interval", type=float, default=30.0)
    submit.add_argument("--timeout-seconds", type=float)
    submit.add_argument("--output-dir", type=Path)
    submit.add_argument("--download-artifacts", action="store_true")

    status = sub.add_parser("status", help="Fetch run status")
    status.add_argument("--run-id", required=True)

    result = sub.add_parser("result", help="Fetch compact run result")
    result.add_argument("--run-id", required=True)

    artifacts = sub.add_parser("artifacts", help="List artifacts or download available artifacts")
    artifacts.add_argument("--run-id", required=True)
    artifacts.add_argument("--download-dir", type=Path)

    download = sub.add_parser("download", help="Download one artifact")
    download.add_argument("--run-id", required=True)
    download.add_argument("--artifact-id", required=True)
    download.add_argument("--output-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    client = _client_from_args(args)

    try:
        if args.command == "apply-key":
            _print_json(
                client.submit_key_application(
                    email=args.email,
                    use_case=args.use_case,
                    contact_name=args.contact_name,
                    organization=args.organization,
                    requested_profile=args.requested_profile,
                    expected_monthly_runs=args.expected_monthly_runs,
                )
            )
            return 0

        if args.command == "issue-key":
            _print_json(
                client.issue_api_key(
                    application_id=args.application_id,
                    client_name=args.client_name,
                    label=args.label,
                    allowed_profiles=args.allowed_profiles,
                    scopes=args.scopes or DEFAULT_SCOPES,
                    valid_for_days=args.valid_for_days,
                    admin_note=args.admin_note,
                )
            )
            return 0

        if args.command == "prepare-phylo":
            _print_json(
                prepare_phylo_inputs(
                    msa_path=args.msa,
                    output_dir=args.out_dir,
                    groups_file=args.groups_file,
                    species=args.species,
                    reference_id=args.reference_id,
                    reference_fasta=args.reference_fasta,
                    target_group=args.target_group,
                    citations=args.citations,
                    literature_note=args.literature_note,
                    allow_ungrouped=args.allow_ungrouped,
                    allow_unassigned=args.allow_unassigned,
                )
            )
            return 0

        if args.command == "submit":
            file_specs = []
            upload_paths: list[tuple[str, Path]] = []
            for field, path in [
                ("msa_file", args.msa),
                ("tree_file", args.tree),
                ("genbank_file", args.genbank),
            ]:
                if path:
                    file_specs.append(_file_spec(field, path))
                    upload_paths.append((field, path))
            if not file_specs:
                raise ValueError("Pass at least one file: --msa, --tree, or --genbank")
            config = _load_json_value(args.config_json, args.config_file, default={"mode": args.mode})
            annotation = _load_json_value(args.annotation_json, args.annotation_file)
            metadata = _load_json_value(args.metadata_json, args.metadata_file)
            created = client.create_run(
                mode=args.mode,
                profile=args.profile,
                config=config,
                annotation=annotation,
                metadata=metadata,
                files=file_specs,
                idempotency_key=args.idempotency_key,
            )
            for field, path in upload_paths:
                client.upload_file(created["run_id"], field, path, created["chunk_size_bytes"])
            started = client.start_run(created["run_id"])
            output: dict[str, Any] = {"created": created, "started": started}
            if args.wait:
                output["status"] = client.wait_for_terminal(
                    created["run_id"],
                    poll_interval=args.poll_interval,
                    timeout_seconds=args.timeout_seconds,
                )
                output["result"] = client.get_result(created["run_id"])
                output["artifacts"] = client.list_artifacts(created["run_id"])
            if args.output_dir:
                args.output_dir.mkdir(parents=True, exist_ok=True)
                (args.output_dir / "run.json").write_text(
                    json.dumps(output, ensure_ascii=False, indent=2),
                    encoding="utf-8",
                )
                if args.download_artifacts and output.get("status", {}).get("status") == "succeeded":
                    output["downloaded_artifacts"] = _download_available(
                        client,
                        created["run_id"],
                        args.output_dir,
                    )
            _print_json(output)
            return 0

        if args.command == "status":
            _print_json(client.get_status(args.run_id))
            return 0

        if args.command == "result":
            _print_json(client.get_result(args.run_id))
            return 0

        if args.command == "artifacts":
            manifest = client.list_artifacts(args.run_id)
            if args.download_dir:
                manifest["downloaded_artifacts"] = _download_available(client, args.run_id, args.download_dir)
            _print_json(manifest)
            return 0

        if args.command == "download":
            path = client.download_artifact(args.run_id, args.artifact_id, args.output_dir)
            _print_json({"artifact_id": args.artifact_id, "path": str(path)})
            return 0

    except (AgentApiError, TimeoutError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 1

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
