# VirusPrimerPro Agent API Contract

Base service URL examples:

- `http://127.0.0.1:3006`
- `https://virusprimerpro.example.org`

All Agent API paths are under `/api/v1`.

## Authentication

Agent requests:

```http
Authorization: Bearer vpp_live_<prefix>_<secret>
```

or:

```http
X-API-Key: vpp_live_<prefix>_<secret>
```

Admin key issuance:

```http
X-Agent-Admin-Token: <admin token>
```

## Key Endpoints

`POST /api/v1/key-applications`

```json
{
  "contact_name": "Agent Operator",
  "email": "operator@example.org",
  "organization": "Example Lab",
  "use_case": "Automated primer design from curated alignments",
  "requested_profile": "standard",
  "expected_monthly_runs": 20
}
```

`POST /api/v1/admin/api-keys`

```json
{
  "application_id": "app_...",
  "client_name": "Example Agent",
  "label": "production",
  "allowed_profiles": ["standard"],
  "scopes": ["agent:runs:create", "agent:runs:read", "agent:artifacts:read"],
  "valid_for_days": 90
}
```

## Run Endpoints

`POST /api/v1/agent/runs`

```json
{
  "mode": "primer_site",
  "profile": "standard",
  "config": {
    "mode": "primer_site",
    "target_coverage": 0.95,
    "amplicon_min": 100,
    "amplicon_max": 400
  },
  "files": [
    {
      "field": "msa_file",
      "name": "aligned.fasta",
      "size_bytes": 123456,
      "mime_type": "application/octet-stream"
    }
  ]
}
```

Response includes `run_id`, `chunk_size_bytes`, per-file `total_parts`, and links.

`PUT /api/v1/agent/runs/{run_id}/files/{file_field}/parts/{part_no}`

Required upload headers:

- `X-Chunk-Checksum-Sha256`: lowercase SHA-256 of this chunk
- `X-Chunk-Size`: bytes in this chunk
- `X-Chunk-Offset`: byte offset of this chunk
- `X-Total-Parts`: total chunks for this file
- `Content-Type: application/octet-stream`

`POST /api/v1/agent/runs/{run_id}/start`

Returns `queued` quickly. Poll status instead of holding the request.

`GET /api/v1/agent/runs/{run_id}`

Terminal statuses: `succeeded`, `failed`, `aborted`.

`GET /api/v1/agent/runs/{run_id}/upload`

Returns upload progress.

`GET /api/v1/agent/runs/{run_id}/result`

Returns a compact JSON result. Before success, fields are `null` and the current status/message is returned.

`GET /api/v1/agent/runs/{run_id}/artifacts`

Lists whitelisted artifact IDs and availability.

`GET /api/v1/agent/runs/{run_id}/artifacts/{artifact_id}`

Downloads one artifact.

## Artifact IDs

- `run_summary`
- `job_summary`
- `diagnostics`
- `primer_pairs`
- `primer_pairs_summary`
- `primer_candidates`
- `primer_coverage`
- `panel_plan`
- `primer_pairs_csv`
- `degenerate_primers`
- `primer_pool`
- `coverage_report`
- `conserved_regions`
- `conserved_points`
- `max_end_position`
- `filtered_kmers`
- `filtered_kmers_secondary`
- `primers_fasta`
- `primer_onebind`
- `primer_alignment_summary`
- `phylo_project_summary`
- `phylo_groups`
- `phylo_group_profiles`
- `phylo_group_windows`
- `phylo_guide_metadata`
- `phylo_group_fasta_manifest`
- `config`

## Common Errors

- `401 Missing API key`: set `VPP_AGENT_API_KEY` or pass `--api-key`.
- `403 API key does not have required scope`: issue a key with the needed scope.
- `403 API key is not allowed to use this profile`: use `standard` or request profile approval.
- `404` during chunk upload: verify the URL contains `/files/{field}/parts/{part_no}`.
- `409` on `/start`: upload is incomplete or the run is already started.
