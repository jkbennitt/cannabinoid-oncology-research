from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
CURATED_DIR = REPO_ROOT / "data" / "curated"
LICENSE_LANE_PERMISSIVE = "permissive_core"


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_row_sha256(row: dict[str, Any]) -> str:
    content = {k: v for k, v in row.items() if k != "provenance_sha256"}
    payload = json.dumps(content, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def stamp_row_provenance(
    row: dict[str, Any],
    source_id: str,
    evidence_tier: str | None,
    endpoint_class: str | None,
    license_lane: str = LICENSE_LANE_PERMISSIVE,
) -> dict[str, Any]:
    row["source_id"] = source_id
    row["evidence_tier"] = evidence_tier
    row["endpoint_class"] = endpoint_class
    row["license_lane"] = license_lane
    row["provenance_sha256"] = canonical_row_sha256(row)
    return row
