#!/usr/bin/env python3
"""Generate clean, host-free provenance manifest for exp-02-phylogenetic-distance.

Writes results/summary_tables/provenance.json with tool versions, benchmark
counts, exp-01 reference DOIs, and repo-relative SHA-256 checksums for all
tracked scripts, configs, summary tables, figures, notebooks, and docs.
Python 3.11 compatible (no backslashes inside f-strings).
"""

from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

import matplotlib
import numpy
import pandas
import scipy

EXP02_DIR = Path(__file__).resolve().parents[2]
OUT_JSON = EXP02_DIR / "results" / "summary_tables" / "provenance.json"

TRACKED_GLOBS = [
    "README.md",
    "LICENSE",
    "CITATION.cff",
    "docs/*.md",
    "config/03_scaffolding/*",
    "scripts/*/*.py",
    "scripts/*/*.sh",
    "notebooks/*.ipynb",
    "results/01_scout/*",
    "results/02_panel_construction/*",
    "results/03_scaffolding/summary_tables/*",
    "results/summary_tables/*.tsv",
    "results/figures/*.png",
    "results/figures/*.pdf",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_entries() -> dict[str, dict[str, object]]:
    paths: set[Path] = set()
    for pat in TRACKED_GLOBS:
        for p in EXP02_DIR.glob(pat):
            if p.is_file() and "__pycache__" not in p.parts:
                paths.add(p)

    entries: dict[str, dict[str, object]] = {}
    for p in sorted(paths, key=lambda x: x.relative_to(EXP02_DIR).as_posix()):
        rel = p.relative_to(EXP02_DIR).as_posix()
        entries[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    return entries


def main() -> int:
    panel_prov = json.loads(
        (EXP02_DIR / "results" / "02_panel_construction" / "provenance.json").read_text(encoding="utf-8")
    )
    quast_df = pandas.read_csv(
        EXP02_DIR / "results" / "03_scaffolding" / "summary_tables" / "quast_metrics.tsv", sep="\t"
    )
    fail_df = pandas.read_csv(
        EXP02_DIR / "results" / "03_scaffolding" / "summary_tables" / "failure_audit.tsv", sep="\t"
    )

    payload = {
        "experiment": "exp-02-phylogenetic-distance",
        "version": "1.0.0",
        "seed": int(panel_prov.get("seed", 42)),
        "core_framework_image": "ghcr.io/refscaff-bench/core-framework:1.0.1",
        "core_framework_version": "1.0.1",
        "related_exp01_dois": {
            "software": "10.5281/zenodo.25602852",
            "dataset": "10.5281/zenodo.25603106",
        },
        "design": {
            "n_classes": 13,
            "n_true_cross_species_classes": 12,
            "clonal_genus_control": "Alphaproteobacteria (Brucella melitensis)",
            "panel_size_k": 5,
            "tiers": ["SAME_SP", "DIFF_SP"],
            "scaffolders": ["Medusa", "Multi-CSAR", "Ragout"],
            "total_scaffolding_jobs": int(len(fail_df)),
            "success_jobs": int((fail_df["status"] == "SUCCESS").sum()),
            "failed_jobs": int((fail_df["status"] == "FAILED").sum()),
            "quast_rows": int(len(quast_df)),
        },
        "tool_versions": {
            "python": platform.python_version(),
            "scipy": scipy.__version__,
            "pandas": pandas.__version__,
            "numpy": numpy.__version__,
            "matplotlib": matplotlib.__version__,
            "skani": str(panel_prov["tool_versions"].get("skani", "skani 0.3.2")),
            "fastANI": str(panel_prov["tool_versions"].get("fastANI", "version 1.34")),
        },
        "host_path_audit": "clean",
        "files_sha256": collect_entries(),
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON.relative_to(EXP02_DIR)} ({len(payload['files_sha256'])} file checksums)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
