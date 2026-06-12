#!/usr/bin/env python3
"""Batch orchestration helper for VirusPrimerPro Agent API runs."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from vpp_agent_api import TERMINAL_STATUSES, VirusPrimerProClient, _file_spec  # noqa: E402


def read_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(value: Any, path: str | Path) -> None:
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def normalize_batch(payload: Any) -> list[dict[str, Any]]:
    if isinstance(payload, dict) and isinstance(payload.get("runs"), list):
        return payload["runs"]
    if isinstance(payload, list):
        return payload
    raise ValueError("batch manifest must be a JSON list or an object with runs[]")


def client_from_args(args: argparse.Namespace) -> VirusPrimerProClient:
    api_key = args.api_key
    if not api_key and args.api_key_env:
        import os

        api_key = os.environ.get(args.api_key_env)
    return VirusPrimerProClient(base_url=args.base_url or "http://127.0.0.1:3006", api_key=api_key)


def submit_generic_run(
    client: VirusPrimerProClient,
    item: dict[str, Any],
    wait: bool,
    poll_interval: int,
) -> dict[str, Any]:
    mode = item["mode"]
    file_specs = []
    uploads: list[tuple[str, Path]] = []
    field_map = {
        "msa": "msa_file",
        "tree": "tree_file",
        "annotation_file": "annotation_file",
        "genbank": "genbank_file",
    }
    for key, field_name in field_map.items():
        if item.get(key):
            path = Path(item[key])
            file_specs.append(_file_spec(field_name, path))
            uploads.append((field_name, path))
    annotation = read_json(item["annotation_file"]) if item.get("annotation_file") else None
    created = client.create_run(
        mode=mode,
        profile=item.get("profile", "standard"),
        config=item.get("config") or {"mode": mode},
        files=file_specs,
        annotation=annotation,
        metadata={"batch_name": item.get("name")} if item.get("name") else None,
        idempotency_key=item.get("idempotency_key"),
    )
    for field_name, path in uploads:
        client.upload_file(created["run_id"], field_name, path, created["chunk_size_bytes"])
    started = client.start_run(created["run_id"])
    result: dict[str, Any] = {
        "run_id": created["run_id"],
        "status": started.get("status", "queued"),
        "created": created,
        "started": started,
    }
    if wait:
        status = client.wait_for_terminal(created["run_id"], poll_interval=poll_interval)
        result["status"] = status.get("status")
        result["last_status"] = status
    return result


def cmd_make_batch(args: argparse.Namespace) -> int:
    modes = args.mode or ["primer_site"]
    profiles = args.profile or ["standard"]
    runs = []
    for mode in modes:
        for profile in profiles:
            run = {
                "name": f"{mode}_{profile}",
                "mode": mode,
                "profile": profile,
                "msa": args.msa,
                "config": {"mode": mode, **(read_json(args.config_json) if args.config_json else {})},
            }
            if args.tree:
                run["tree"] = args.tree
            if args.annotation_file:
                run["annotation_file"] = args.annotation_file
            if args.genbank:
                run["genbank"] = args.genbank
            runs.append(run)
    write_json({"runs": runs}, args.output)
    return 0


def cmd_submit_batch(args: argparse.Namespace) -> int:
    client = client_from_args(args)
    runs = normalize_batch(read_json(args.batch_json))
    state = {
        "created_at_unix": int(time.time()),
        "batch_json": str(args.batch_json),
        "runs": [],
    }
    for item in runs:
        config = item.get("config") or {"mode": item["mode"]}
        item = {**item, "config": config}
        result = submit_generic_run(client, item, wait=args.wait, poll_interval=args.poll_interval)
        state["runs"].append(
            {
                "name": item.get("name"),
                "mode": item["mode"],
                "profile": item.get("profile", "standard"),
                "run_id": result.get("run_id"),
                "status": result.get("status"),
                "last_status": result,
            }
        )
        write_json(state, args.output)
    return 0


def cmd_poll_batch(args: argparse.Namespace) -> int:
    client = client_from_args(args)
    state = read_json(args.state_json)
    deadline = time.time() + args.max_wait_seconds if args.max_wait_seconds else None
    while True:
        all_terminal = True
        for item in state.get("runs", []):
            run_id = item.get("run_id")
            if not run_id:
                item["status"] = "missing_run_id"
                continue
            if item.get("status") in TERMINAL_STATUSES and not args.refresh_terminal:
                continue
            status = client.get_status(run_id)
            item["status"] = status.get("status")
            item["last_status"] = status
            if item["status"] not in TERMINAL_STATUSES:
                all_terminal = False
        state["last_polled_unix"] = int(time.time())
        write_json(state, args.output)
        if all_terminal or not args.watch:
            break
        if deadline and time.time() >= deadline:
            break
        time.sleep(args.poll_interval)
    return 0


def summarize_runs(runs: list[dict[str, Any]]) -> dict[str, Any]:
    counts: dict[str, int] = {}
    for item in runs:
        status = item.get("status") or item.get("last_status", {}).get("status") or "unknown"
        counts[status] = counts.get(status, 0) + 1
    total = len(runs)
    terminal = sum(counts.get(status, 0) for status in TERMINAL_STATUSES)
    return {
        "total": total,
        "status_counts": counts,
        "terminal_count": terminal,
        "running_count": total - terminal,
        "success_count": counts.get("succeeded", 0),
        "failed_count": counts.get("failed", 0),
        "succeeded_run_ids": [item.get("run_id") for item in runs if item.get("status") == "succeeded"],
        "failed_run_ids": [item.get("run_id") for item in runs if item.get("status") == "failed"],
    }


def cmd_summarize_runs(args: argparse.Namespace) -> int:
    payload = read_json(args.input)
    runs = payload.get("runs") if isinstance(payload, dict) else payload
    if not isinstance(runs, list):
        raise ValueError("input must be a batch state object or run list")
    summary = summarize_runs(runs)
    summary["status"] = "fail" if summary["failed_count"] else ("running" if summary["running_count"] else "pass")
    write_json(summary, args.output)
    return 0 if summary["status"] != "fail" or not args.fail_on_failed else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Batch submit, poll, and summarize Agent API runs")
    sub = parser.add_subparsers(dest="command", required=True)

    make = sub.add_parser("make-batch", help="Create a simple batch manifest from shared inputs")
    make.add_argument("--msa", required=True)
    make.add_argument("--tree")
    make.add_argument("--annotation-file")
    make.add_argument("--genbank")
    make.add_argument("--mode", action="append")
    make.add_argument("--profile", action="append")
    make.add_argument("--config-json")
    make.add_argument("--output", required=True)
    make.set_defaults(func=cmd_make_batch)

    submit = sub.add_parser("submit-batch", help="Submit all runs from a batch manifest")
    submit.add_argument("--batch-json", required=True)
    submit.add_argument("--output", required=True)
    submit.add_argument("--base-url")
    submit.add_argument("--api-key")
    submit.add_argument("--api-key-env", default="VPP_AGENT_API_KEY")
    submit.add_argument("--wait", action="store_true")
    submit.add_argument("--poll-interval", type=int, default=30)
    submit.set_defaults(func=cmd_submit_batch)

    poll = sub.add_parser("poll-batch", help="Poll run IDs from a batch state JSON")
    poll.add_argument("--state-json", required=True)
    poll.add_argument("--output", required=True)
    poll.add_argument("--base-url")
    poll.add_argument("--api-key")
    poll.add_argument("--api-key-env", default="VPP_AGENT_API_KEY")
    poll.add_argument("--watch", action="store_true")
    poll.add_argument("--poll-interval", type=int, default=30)
    poll.add_argument("--max-wait-seconds", type=int, default=0)
    poll.add_argument("--refresh-terminal", action="store_true")
    poll.set_defaults(func=cmd_poll_batch)

    summarize = sub.add_parser("summarize-runs", help="Summarize batch state statuses")
    summarize.add_argument("--input", required=True)
    summarize.add_argument("--output", required=True)
    summarize.add_argument("--fail-on-failed", action="store_true")
    summarize.set_defaults(func=cmd_summarize_runs)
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
