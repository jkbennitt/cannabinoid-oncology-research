#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
CURATED_DIR = REPO_ROOT / "data" / "curated"
DEFAULT_PLUGINS_ROOT = Path(
    os.environ.get("AGY_PLUGINS_DIR", str(Path.home() / ".gemini" / "config" / "plugins"))
)

LICENSE_LANE_PERMISSIVE = "permissive_core"
LICENSE_LANE_SHARE_ALIKE_CC_BY_SA = "share_alike_cc_by_sa_3_0"

CORE_PANEL_GENES: list[tuple[str, str, str]] = [
    ("CNR1", "receptor_channel", "Cannabinoid receptor 1 (CB1)"),
    ("CNR2", "receptor_channel", "Cannabinoid receptor 2 (CB2)"),
    ("GPR55", "receptor_channel", "G protein-coupled receptor 55"),
    ("GPR18", "receptor_channel", "G protein-coupled receptor 18"),
    ("GPR119", "receptor_channel", "G protein-coupled receptor 119"),
    ("TRPV1", "receptor_channel", "Transient receptor potential vanilloid 1"),
    ("TRPV2", "receptor_channel", "Transient receptor potential vanilloid 2"),
    ("TRPA1", "receptor_channel", "Transient receptor potential ankyrin 1"),
    ("TRPM8", "receptor_channel", "Transient receptor potential melastatin 8"),
    ("PPARG", "receptor_channel", "Peroxisome proliferator-activated receptor gamma"),
    ("FAAH", "endocannabinoid_enzyme", "Fatty acid amide hydrolase"),
    ("MGLL", "endocannabinoid_enzyme", "Monoglyceride lipase"),
    ("ABCB1", "efflux_transporter", "P-glycoprotein multidrug efflux transporter"),
    ("ABCG2", "efflux_transporter", "Breast cancer resistance protein (BCRP)"),
    ("CYP2C9", "cyp450_enzyme", "Cytochrome P450 2C9"),
    ("CYP2C19", "cyp450_enzyme", "Cytochrome P450 2C19"),
    ("CYP3A4", "cyp450_enzyme", "Cytochrome P450 3A4"),
]

THERAPEUTIC_SYMBOLS: frozenset[str] = frozenset(
    sym for sym, cat, _ in CORE_PANEL_GENES if cat in ("receptor_channel", "endocannabinoid_enzyme")
)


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
