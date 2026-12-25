#!/usr/bin/env python3
"""Generate core-framework v1.0.1 configs and 5-column samples.tsv for exp-02."""

from pathlib import Path
import csv

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = REPO_ROOT / "data"
TARGETS_TSV = DATA_ROOT / "targets" / "verified_13_targets.tsv"
PANEL_SUMMARY = REPO_ROOT / "results" / "02_panel_construction" / "panel_summary_by_class_tier.tsv"
CFG_DIR = REPO_ROOT / "config" / "03_scaffolding"
CFG_DIR.mkdir(parents=True, exist_ok=True)


def find_target_file(subdir: Path, accession: str) -> str:
    matches = sorted(subdir.glob(f"*{accession}*.fna"))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected 1 FASTA for {accession} in {subdir}, found {matches}")
    return str(matches[0].relative_to(DATA_ROOT))


def build_config_yaml(exp_id: str, title: str, samples_path: str, results_dir: str) -> str:
    return f"""experiment:
  id: {exp_id}
  title: {title}
  description: Paired same-species vs congeneric cross-species scaffolding benchmark (k=5, default parameters).

paths:
  samples_tsv: {samples_path}
  data_root: /data
  results_dir: {results_dir}
  work_dir: {results_dir}/work
  databases_dir: null

sanitization:
  allowed_alphabet: ATCGN
  replace_char: N
  enforce_unique_headers_for_ragout: true

scaffolders:
  enabled:
    - medusa
    - multicsar
    - ragout

conditions:
  - condition_id: K05_DEFAULT
    panel_top_k: 5
    medusa_params:
      distance_estimation: false
      weighting_w2: false
      random_rounds: 5
    multicsar_params:
      aligner: nuc
      weighting: false
    ragout_params:
      tree_mode: auto_synteny
      synteny_blocks_schedule:
        - [5000, 500, 100]
        - [500, 100, 50]
      refine: false
      solid_scaffolds: false
      repeats: false
      include_unplaced: true
    standardization:
      gap_padding_mode: native
      fixed_gap_bp: 100

ani:
  enabled: false
  method: skani
  anti_leakage_max_ani: 100.0

mining:
  enabled: false

execution:
  threads_per_job: 4
  scaffolder_timeout_sec: 21600
  keep_workdirs: false
"""


def main() -> None:
    with TARGETS_TSV.open("r", encoding="utf-8") as fh:
        targets = list(csv.DictReader(fh, delimiter="\t"))

    class_col = "class_name" if "class_name" in targets[0] else "class"
    draft_col = next(c for c in targets[0] if "draft" in c.lower() and "acc" in c.lower())
    gt_col = next(c for c in targets[0] if ("gt" in c.lower() or "ground" in c.lower() or "ref" in c.lower()) and "acc" in c.lower())

    rows = []
    for rec in targets:
        cls = rec[class_col].strip()
        draft_rel = find_target_file(DATA_ROOT / "targets" / "draft", rec[draft_col].strip())
        gt_rel = find_target_file(DATA_ROOT / "targets" / "ground_truth", rec[gt_col].strip())

        for tier in ("SAME_SP", "DIFF_SP"):
            sample_id = f"{cls}__{tier}"
            guides_rel = f"references/panels/{sample_id}"
            guides_abs = DATA_ROOT / guides_rel
            fna_files = sorted(guides_abs.glob("*.fna"))
            assert len(fna_files) == 5, f"{guides_abs} has {len(fna_files)} .fna files (expected 5)"
            assert not any(p.is_symlink() for p in fna_files), f"Symlink detected in {guides_abs}"
            rows.append({
                "sample_id": sample_id,
                "group": tier,
                "target_fasta": draft_rel,
                "guides_dir": guides_rel,
                "reference_fasta": gt_rel,
            })

    assert len(rows) == 26, f"Expected 26 rows, got {len(rows)}"

    fieldnames = ["sample_id", "group", "target_fasta", "guides_dir", "reference_fasta"]
    prod_tsv = CFG_DIR / "samples.tsv"
    with prod_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    smoke_rows = [r for r in rows if r["sample_id"].startswith("Chlamydiia__")]
    assert len(smoke_rows) == 2
    smoke_tsv = CFG_DIR / "smoke_samples.tsv"
    with smoke_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(smoke_rows)

    (CFG_DIR / "config.yaml").write_text(
        build_config_yaml("exp-02", "Phylogenetic Distance Benchmarking", "/config/samples.tsv", "/results"),
        encoding="utf-8",
    )
    (CFG_DIR / "smoke_config.yaml").write_text(
        build_config_yaml("exp-02", "Phylogenetic Distance Smoke Test", "/config/smoke_samples.tsv", "/results"),
        encoding="utf-8",
    )
    print(f"OK: Wrote {prod_tsv} (26 rows), {smoke_tsv} (2 rows), config.yaml, and smoke_config.yaml")


if __name__ == "__main__":
    main()
