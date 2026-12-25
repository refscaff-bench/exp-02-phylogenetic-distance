# RefScaff-Bench Experiment 02: Phylogenetic Distance and Species-Boundary Scaffolding

This repository tests how reference-guided bacterial genome scaffolding responds when same-species reference panels (`SAME_SP`) are replaced by congeneric cross-species panels (`DIFF_SP`) at fixed panel size `k = 5`. It evaluates MeDuSa, Multi-CSAR, and Ragout v2.3 under default user parameters inside the frozen `core-framework v1.0.1` container (`78` scaffolding jobs, `124` QUAST rows) across the same 13 bacterial Classes and 9 Phyla used in `exp-01-reference-count`.

Project page: https://refscaff-bench.github.io/projects/exp-02/ | Documentation: https://refscaff-bench.github.io/docs/experiments/exp_02_phylogenetic_distance.html | Core pipeline: https://github.com/refscaff-bench/core-framework | Related benchmark (`exp-01`): Software `https://doi.org/10.5281/zenodo.25602852`, Dataset `https://doi.org/10.5281/zenodo.25603106`

## Repository layout

```text
exp-02-phylogenetic-distance/
├── CITATION.cff                                      # CFF 1.2.0 citation metadata (v1.0.0)
├── LICENSE                                           # MIT License
├── README.md                                         # Summary tables, figures, and reproduction guide
├── config/
│   └── 03_scaffolding/                               # Portable core-framework v1.0.1 config and sample sheets
├── docs/
│   └── METHODOLOGY.md                                # Design, anti-leakage rules, statistics, and references
├── notebooks/
│   ├── 01_cohort_and_phylogenetic_panels.ipynb       # Target SHA-256 check, panels, ANI audit, fig01-fig02
│   └── 02_scaffolding_results_and_statistics.ipynb   # Outcomes, tests, controls, fig03-fig06, decision table
├── results/
│   ├── 01_scout/                                     # Metadata pool and intrageneric ANI scout tables
│   ├── 02_panel_construction/                        # 130-genome manifest, anti-leakage audit, provenance
│   ├── 03_scaffolding/
│   │   └── summary_tables/                           # quast_metrics.{tsv,csv}, failure_audit.tsv, portal_export.json
│   ├── summary_tables/                               # Master table, Wilcoxon/Friedman/Spearman TSVs, provenance.json
│   └── figures/                                      # Publication PDF and 300 DPI PNG figures (fig01-fig06)
└── scripts/
    ├── 01_scout/                                     # Offline pool audit and ANI scouting script
    ├── 02_panel_construction/                        # Locked 2-tier panel builder and fig01-fig02 plotting script
    ├── 03_scaffolding/                               # Portable config generator and udocker launcher (v1.0.1)
    └── 04_analysis/                                  # Non-parametric stats, fig03-fig06 plotting, provenance
```

## Benchmark stages and results

| Stage | Scope | Main numbers |
| :--- | :--- | :--- |
| Intrageneric ANI scout | Deterministic (`seed = 42`) NCBI GenBank HQ pool audit and `518`-genome distance profile (`skani 0.3.2`, `fastANI 1.34`) across 13 bacterial Classes | Confirmed `>= 95%` ANI taxonomic synonyms in 5 non-clonal genera; identified *B. fragilis* Div I/II split (`7/70` Div I, `63/70` Div II) and *Brucella* clonal complex (`0/140` `< 97.6%` ANI) |
| Locked 2-tier panels | `13` Classes × `2` tiers (`SAME_SP` vs. `DIFF_SP`) × `k = 5` genomes (`130` staged `.fna` files), 4-key metadata hold-out, `0.70-1.30` length ratio | `0/130` leakage violations; `65/65` `SAME_SP` `>= 95%` ANI (`B. fragilis` purified to `5/5` Div I); `60/60` true cross-species `DIFF_SP` `< 95%` ANI; `5/5` *B. melitensis* tagged `clonal_genus_control` |
| Containerized execution | `core-framework v1.0.1` (`K05_DEFAULT`: MeDuSa, Multi-CSAR `--nuc`, Ragout v2.3 `include_unplaced: true`), `78` jobs | `72/78` `SUCCESS` (`26/26` MeDuSa, `26/26` Multi-CSAR, `20/26` Ragout); `6/13` Ragout `DIFF_SP` Sibelia crashes (`exit_code = 1`, `42.1 min`) and `2/13` silent no-ops; `217.1 min` total compute (`82.3%` Ragout) |
| Statistical synthesis | Paired Wilcoxon + Holm-Bonferroni, Friedman + Kendall's `W`, Spearman dose-response (`true_cross_sp_12` primary, `all_13` sensitivity) | Ragout ITT `auNGA_norm` drops from `0.240` to `0.065` (`p_adj = 0.0015`, `r = -1.00`); Multi-CSAR drops genome fraction in `12/12` true cross-species Classes (`p_adj = 0.0015`, max `-28.0 pp`); misassemblies scale with `draft_seqs` (`rho = +0.875` MeDuSa, `+0.838` Multi-CSAR) |

## Headline paired comparison (`true_cross_sp_12`, `k = 5`)

Medians across the 12 true cross-species bacterial Classes (`results/summary_tables/descriptive_summary.tsv`). The *Brucella melitensis* clonal-genus control (`99.62%` `DIFF_SP` `fastANI`) is analyzed separately in `all_13` and `notebooks/02_scaffolding_results_and_statistics.ipynb`.

| Assembly | Tier | OK / no-op | `auNGA_norm` (ITT) | `auNGA_norm` (obs) | Misassemblies (obs) | Genome frac. (%) | `N's / 100 kbp` | Wall time (s) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Target draft | Baseline | 12 / 0 | 0.0566 | 0.0566 | 1.0 | 98.11 | 0.3 | 0.0 |
| MeDuSa | `SAME_SP` | 12 / 0 | 0.1809 | 0.1809 | 17.0 | 98.19 | 113.6 | 44.5 |
| MeDuSa | `DIFF_SP` | 12 / 0 | 0.0802 | 0.0802 | 18.0 | 98.16 | 73.0 | 43.5 |
| Multi-CSAR | `SAME_SP` | 12 / 0 | 0.3554 | 0.3554 | 6.5 | 97.92 | 240.0 | 29.8 |
| Multi-CSAR | `DIFF_SP` | 12 / 0 | 0.2334 | 0.2334 | 18.0 | 96.36 | 167.7 | 38.1 |
| Ragout v2.3 | `SAME_SP` | 12 / 0 | 0.2397 | 0.2397 | 4.5 | 98.15 | 4,782.9 | 361.7 |
| Ragout v2.3 | `DIFF_SP` | 6 / 2 | 0.0647 | 0.0863 | 5.0 | 98.28 | 937.2 | 481.6 |

Below `~45%` `fastANI` Aligned Fraction (`~82%` ANI), Ragout crashed in `6/8` panels and returned unchanged drafts in `2/8`. On `DIFF_SP` (*n* = 13), Multi-CSAR ran `12.6x` faster than Ragout (`38.1 s` vs. `481.6 s` on `true_cross_sp_12`) and kept higher contiguity than both peers (`p_adj = 0.0029`, `r = +0.974`), but lost genome fraction as Aligned Fraction declined (`rho = +0.797`, `p = 0.0011`; `-28.0 pp` in *M. bovis*, `-17.0 pp` in *C. perfringens*, `-12.8 pp` in *B. fragilis*).

## Figures

- `fig01_phylogenetic_ani_landscape.{pdf,png}`: Paired `SAME_SP` and `DIFF_SP` `fastANI` spans for all 13 bacterial Classes (`k = 5`).
- `fig02_ani_vs_aligned_fraction.{pdf,png}`: `fastANI` vs. Aligned Fraction for all 130 staged genomes, length-ratio QC bounds, and distinct species counts.
- `fig03_tier_shift_contiguity_misassemblies.{pdf,png}`: Paired `SAME_SP` vs. `DIFF_SP` `auNGA_norm` and extensive misassembly shifts (`true_cross_sp_12` with *B. melitensis* overlaid).
- `fig04_failure_mode_taxonomy.{pdf,png}`: Ragout Sibelia collapse cliff, Multi-CSAR silent contig deletion vs. Aligned Fraction, and fragmentation-driven misassembly inflation.
- `fig05_per_class_heatmap.{pdf,png}`: 13-Class × arm matrices for `auNGA_norm` and `Δ Genome Fraction` ordered by `DIFF_SP` `fastANI`.
- `fig06_pareto_and_runtime.{pdf,png}`: Contiguity-vs-misassembly Pareto shift and wall-clock runtime / compute share across the 78 jobs.

![Figure 3: Paired species-boundary shift](results/figures/fig03_tier_shift_contiguity_misassemblies.png)

![Figure 4: Cross-species failure-mode taxonomy](results/figures/fig04_failure_mode_taxonomy.png)

## Reproducing the workflow

1. Intrageneric ANI scout (requires local NCBI GenBank assembly summary and taxonomy dump):

```bash
python3 scripts/01_scout/scout_phylogenetic_landscape.py
```

2. Locked 2-tier panel staging, verification, and Chapter 1-2 figures:

```bash
python3 scripts/02_panel_construction/build_exp02_panels.py
python3 scripts/02_panel_construction/plot_panel_landscape.py
jupyter nbconvert --to notebook --execute --inplace notebooks/01_cohort_and_phylogenetic_panels.ipynb
```

3. Containerized scaffolding (`core-framework v1.0.1` via `udocker`):

```bash
python3 scripts/03_scaffolding/prepare_scaffolding_configs.py
bash scripts/03_scaffolding/run_exp02_udocker.sh --production --cores 8
```

4. Chapter 3 statistical analysis, publication figures, notebook, and provenance:

```bash
python3 scripts/04_analysis/run_statistical_analysis.py
python3 scripts/04_analysis/plot_scaffolding_results.py
jupyter nbconvert --to notebook --execute --inplace notebooks/02_scaffolding_results_and_statistics.ipynb
python3 scripts/04_analysis/generate_provenance.py
```

## Data availability and citation

Source code for release `v1.0.0` is licensed under the MIT License (`LICENSE`). Citation metadata is in `CITATION.cff`.

- Software archive (Zenodo `v1.0.0`): https://doi.org/10.5281/zenodo.25632940
- Dataset archive (Zenodo `v1.0.0`): https://doi.org/10.5281/zenodo.25633190 (`exp-02-phylogenetic-distance-dataset-v1.0.0.tar.gz`, staged FASTAs, standardized scaffolds, and QUAST outputs).
- All target and reference accessions are listed with SHA-256 digests in `results/02_panel_construction/panel_manifest.tsv` and `results/02_panel_construction/provenance.json`.
- Checksums for tracked scripts, configs, summary tables, figures, notebooks, and docs are recorded in `results/summary_tables/provenance.json`.

Raw sequences (`data/`), logs (`logs/`), per-job scaffolding workdirs (`results/03_scaffolding/work/`), per-sample plots (`results/03_scaffolding/plots/`), HTML reports (`results/03_scaffolding/report/`), and host-tagged execution provenance (`results/03_scaffolding/provenance/`) are excluded via `.gitignore`.

## External dependencies

- `Python >= 3.11` (`pandas`, `numpy`, `scipy`, `matplotlib`, `pyyaml`, `jupyter`)
- `skani 0.3.2` and `fastANI 1.34` (panel construction and distance profiling)
- `udocker` (or Docker/Singularity) with `ghcr.io/refscaff-bench/core-framework:1.0.1` (`MeDuSa v1.6`, `Multi-CSAR`, `Ragout v2.3`, `QUAST v5.3.0`)
