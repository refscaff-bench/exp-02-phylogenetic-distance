# Methodology: Phylogenetic distance and species-boundary scaffolding (`exp-02-phylogenetic-distance`)

## 1. Objective and benchmark questions

This experiment measures how replacing same-species reference genomes with congeneric cross-species genomes affects bacterial assembly scaffolding under default tool settings. All runs use the frozen containerized pipeline `ghcr.io/refscaff-bench/core-framework:1.0.1` (`MeDuSa v1.6`, `Multi-CSAR`, `Ragout v2.3`, and `QUAST v5.3.0`) and the 13-Class target cohort shared with `exp-01-reference-count` (Software DOI: `10.5281/zenodo.25602852`; Dataset DOI: `10.5281/zenodo.25603106`).

Five questions guided the experimental design:

1. How much alignment-aware contiguity (`auNGA_norm`, `NGA50`) drops, and how many extensive misassemblies appear, when `SAME_SP` panels are replaced by congeneric `DIFF_SP` panels at fixed panel size `k = 5`?
2. Below the `95%` prokaryotic ANI species boundary, do default scaffolders still improve contiguity over the unscaffolded draft (`Target`), or do they degrade assembly accuracy?
3. How do tools fail as divergence rises: hard execution crashes (Ragout/Sibelia), silent unchanged outputs (no-ops), silent contig deletion (`genome_fraction_pct` loss in Multi-CSAR `--nuc`), or misassembly inflation?
4. Across the observed intrageneric `fastANI` (`76.9%-99.6%`) and Aligned Fraction (`2.6%-98.4%`) range, where do contiguity gains or execution stability break down?
5. Do NCBI binomial species labels predict scaffolding outcomes, or is genomic ANI and Aligned Fraction the controlling factor?

---

## 2. Target cohort and controlled design

### 2.1 Shared 13-Class target cohort

`exp-02` reuses the exact 13 bacterial draft-to-ground-truth isolate upgrade pairs from `exp-01-reference-count`, covering 13 bacterial Classes and 9 Phyla (`17-314` draft sequences, `0.86-5.06 Mbp`, length ratio within `[0.85, 1.15]`, and `99.97%-100.00%` `skani` ANI between each draft and its finished ground truth). All 26 target FASTA files are checked locally by SHA-256 parity (`results/02_panel_construction/provenance.json`).

### 2.2 Fixed panel size (`k = 5`) and default scaffolder settings

`exp-01` showed that Ragout v2.3 loses contiguity monotonically as panel size increases from `REF_05` to `REF_20` within the same species. Fixing `k = 5` removes panel-size confounding, matches `exp-01` `REF_05` directly, and keeps at least `4x` candidate pool headroom even for the smallest congeneric genus pool (*Elizabethkingia anophelis*, 20 eligible named HQ assemblies in GenBank).

All scaffolders ran with constant default parameters (`config/03_scaffolding/config.yaml`):

| Scaffolder | Key default parameters |
| :--- | :--- |
| MeDuSa | `random_rounds: 5`, `weighting_w2: false`, `distance_estimation: false` |
| Multi-CSAR | `aligner: nuc` (NUCmer), `weighting: false` |
| Ragout v2.3 | `tree_mode: auto_synteny`, `synteny_blocks_schedule: [[5000, 500, 100], [500, 100, 50]]`, `refine: false`, `solid_scaffolds: false`, `repeats: false`, `include_unplaced: true` |

Setting `include_unplaced: true` in Ragout retains all unplaced target contigs so all three tools are scored on the full input sequence space. Alternative parameter tuning (such as `Multi-CSAR --pro`, distance estimation, or custom synteny block schedules) is kept out of this benchmark and reserved for `exp-03-tool-parameters`.

---

## 3. Reference screening, anti-leakage, and species-boundary verification

Candidate references were screened offline and deterministically (`seed = 42`) from NCBI GenBank `assembly_summary_genbank.txt` and NCBI Taxonomy (`nodes.dmp`, `names.dmp`):

1. **Assembly quality parity:** Keep only `version_status == "latest"`, `assembly_level` in `{"Complete Genome", "Chromosome"}`, `1 <= contig_count <= 10`, excluding `metagenome` and `contaminated` RefSeq tags, and requiring `0.70 <= ref_bp / gt_bp <= 1.30`.
2. **Four-key anti-leakage hold-out (`0/130` leaks):** Exclude any assembly matching the target base accession prefix, paired `GCA_`/`GCF_` mirror accession, draft or ground-truth `BioProject`, or draft or ground-truth `BioSample`.
3. **Named-species filter (`DIFF_SP`):** Require the same `genus_taxid`, a different `species_taxid`, and a valid binomial name (dropping `sp.`, `spp.`, `cf.`, `aff.`, `uncultured`, `unclassified`, `metagenome`, and `bacterium` entries).
4. **Empirical `95%` ANI gate (Jain et al., 2018):** All 130 staged panel genomes were profiled against target ground truths using `skani dist --min-af 0`, `skani dist --slow -s 50 -m 200 --min-af 0` (`skani 0.3.2`), and `fastANI --minFraction 0.0` (`fastANI 1.34`):
   - **`SAME_SP` (65/65 genomes >= 95% `skani` ANI and >= 50% AF):** 12 of 13 Classes are identical to `exp-01` `REF_05`. For *Bacteroides fragilis* (`Bacteroidia`), NCBI `taxid 817` lumps Division I (~98.5% ANI) and Division II (~87.4% ANI). `SAME_SP` was therefore purified to 5 verified Division I genomes (`98.52%` median `skani` ANI).
   - **`DIFF_SP` (12 true cross-species Classes, 60/60 genomes < 95% ANI):** Known `>= 95%` ANI taxonomic synonyms (*Bacteroides hominis*, *Fusobacterium nucleatum*, *Mycobacterium canetti*, *M. orygis*, *Chlamydophila parapsittaci*, *Bordetella parapertussis*, *B. bronchiseptica*, and *B. genomosp. 6*) were removed before species-balanced sampling (one top-QC genome per distinct species, with round-robin selection on the two 4-species genera *E. anophelis* and *E. coli* and zero duplicate accessions).
   - **Clonal-genus control (*Brucella melitensis*, `Alphaproteobacteria`):** Zero of 140 eligible named congeneric *Brucella* assemblies fell below `97.6%` ANI. *B. melitensis* was kept and tagged `clonal_genus_control` (`DIFF_SP` median `fastANI = 99.62%`, AF `98.44%`) to separate binomial label changes from genomic divergence.

---

## 4. Metrics and statistical plan

Assemblies were scored with `QUAST v5.3.0` against each isolate's finished ground-truth genome. Contiguity uses self-normalized area-under-`NGAx` (`auNGA_norm = auNGA(Assembly) / auNGA(Reference)` in `[0, 1]`) alongside `NGA50`. Structural accuracy and completeness use extensive `# misassemblies`, `genome_fraction_pct`, `# contigs`, and `N's / 100 kbp`. Operational reliability uses `status` (`SUCCESS` vs. `FAILED`), silent no-op detection (identical contig count, `auNGA_norm`, and misassemblies to `Target`), and `wall_seconds`.

All inferential tests (`scripts/04_analysis/run_statistical_analysis.py`) are non-parametric and reported on both the primary `true_cross_sp_12` cohort (`n = 12`, excluding *B. melitensis*) and the full `all_13` sensitivity cohort (`n = 13`):

- **Within-tool tier shift (`DIFF_SP` vs. `SAME_SP`) and net utility vs. `Target`:** Two-sided paired Wilcoxon signed-rank tests with Holm-Bonferroni adjustment across the three scaffolders (`p_adj_holm`) and matched-pairs rank-biserial correlation (`r`). Ragout is reported under both `available_case` (`n = 6` completed `DIFF_SP` runs) and `target_fallback_itt` (primary ITT, substituting the unscaffolded `Target` draft for the 6 failed jobs).
- **Cross-tool comparisons within each tier:** Friedman omnibus test with Kendall's `W`, followed by Holm-adjusted pairwise Wilcoxon post-hoc tests.
- **Continuous divergence dose-response:** Spearman rank correlation (`rho`) relating panel median `fastANI`, `fastANI` Aligned Fraction, and `draft_seqs` to `auNGA_norm_itt`, `delta_auNGA_vs_target_itt`, `delta_mis_vs_target_itt`, and `delta_gf_vs_target`.

---

## 5. Empirical findings summary

Across the 78 production jobs (`124` QUAST rows, `217.09 min` cumulative wall time), MeDuSa and Multi-CSAR completed `26/26` jobs each. Ragout failed with Sibelia exit code `1` on `6/13` `DIFF_SP` panels (`42.13 min` wasted) and produced silent no-ops on `2/13` additional `DIFF_SP` panels (*Staphylococcus aureus* and *Bacteroides fragilis*). Ragout consumed `82.25%` (`178.56 min`) of total benchmark compute time, MeDuSa `10.93%` (`23.72 min`), and Multi-CSAR `6.82%` (`14.81 min`).

Medians on the primary `true_cross_sp_12` cohort (`results/summary_tables/descriptive_summary.tsv`):

| Assembly | Tier | `n` (OK / no-op) | `auNGA_norm` (ITT) | `auNGA_norm` (obs) | Misassemblies (obs) | Genome frac. (%) | `N's / 100 kbp` | Wall time (s) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Target draft | Baseline | 12 (12 / 0) | 0.0566 | 0.0566 | 1.0 | 98.11 | 0.3 | 0.0 |
| MeDuSa | `SAME_SP` | 12 (12 / 0) | 0.1809 | 0.1809 | 17.0 | 98.19 | 113.6 | 44.5 |
| MeDuSa | `DIFF_SP` | 12 (12 / 0) | 0.0802 | 0.0802 | 18.0 | 98.16 | 73.0 | 43.5 |
| Multi-CSAR | `SAME_SP` | 12 (12 / 0) | 0.3554 | 0.3554 | 6.5 | 97.92 | 240.0 | 29.8 |
| Multi-CSAR | `DIFF_SP` | 12 (12 / 0) | 0.2334 | 0.2334 | 18.0 | 96.36 | 167.7 | 38.1 |
| Ragout v2.3 | `SAME_SP` | 12 (12 / 0) | 0.2397 | 0.2397 | 4.5 | 98.15 | 4,782.9 | 361.7 |
| Ragout v2.3 | `DIFF_SP` | 12 (6 / 2) | 0.0647 | 0.0863 | 5.0 | 98.28 | 937.2 | 481.6 |

Main statistical results (`true_cross_sp_12` unless noted):

- **Species-boundary `auNGA_norm` drop (paired Wilcoxon, Holm-adjusted):** Ragout ITT collapsed significantly (`0.2397 -> 0.0647`, `p_adj = 0.00146`, `r = -1.00`; available-case `n = 6`, `p_raw = 0.03125`, `r = -1.00`). MeDuSa (`0.1809 -> 0.0802`, `p_adj = 0.1045`, `r = -0.64`) and Multi-CSAR (`0.3554 -> 0.2334`, `p_adj = 0.2661`, `r = -0.38`) showed negative median shifts.
- **Silent contig deletion in Multi-CSAR:** Multi-CSAR lost genome fraction in `12/12` true cross-species panels (`97.92% -> 96.36%`, median delta vs. Target `-1.36 pp`, `p_adj = 0.00146`, `r = -1.00`), correlating strongly with `DIFF_SP` `fastANI` AF (`rho = +0.797`, `p = 0.0011`, `n = 13`). Worst losses occurred in *M. bovis* (`-27.99 pp`), *C. perfringens* (`-17.03 pp`), and *B. fragilis* (`-12.78 pp`).
- **Cross-tool ranking on `DIFF_SP`:** Friedman tests were significant for `auNGA_norm_itt` (`W = 0.694`, `p = 0.00024`), `misassemblies_itt` (`W = 0.782`, `p = 8.41e-5`), `genome_fraction_pct_itt` (`W = 0.790`, `p = 7.65e-5`), and `wall_seconds` (`W = 1.000`, `p = 6.14e-6`). Multi-CSAR outperformed both MeDuSa and Ragout on `auNGA_norm_itt` (`p_adj = 0.00293`, `r = +0.974`) and ran `12.6x` faster than Ragout (`38.1 s` vs. `481.6 s`).
- **Ragout synteny collapse cliff:** Below ~`45%` `fastANI` AF (`~82%` ANI), `6/8` panels crashed in Sibelia and `2/8` became silent no-ops. Pooled `delta_auNGA_vs_target_itt` correlated strongly with `fastANI` AF (`rho = +0.860`, `p < 0.0001`, `n = 26`).
- **Fragmentation-driven misassemblies:** On `DIFF_SP` (`n = 13`), `delta_mis_vs_target_itt` correlated tightly with `draft_seqs` for both MeDuSa (`rho = +0.875`, `p = 0.00009`) and Multi-CSAR (`rho = +0.838`, `p = 0.00035`), peaking in *B. pertussis* (`303` seqs: `+146` / `+154`) and *B. fragilis* (`197` seqs: `+54` / `+54`).
- **Biological controls:** In the *B. melitensis* clonal-genus control (`99.62%` `DIFF_SP` `fastANI`), all three tools succeeded with no crashes and `auNGA_norm` of `0.215-0.347`. Purifying *B. fragilis* `SAME_SP` from mixed Division I/II (`exp-01` `REF_05`, `87.34%` `skani` ANI) to Division I (`98.52%` `skani` ANI) increased Ragout `auNGA_norm` from `0.0263` to `0.0429` (`+63.2%`), more than doubled `NGA50` (`114.8 kb` to `255.3 kb`), and lowered `N's / 100 kbp` from `23,086` to `13,755`.

---

## 6. References

1. Bosi, E., Donati, B., Galardini, M., Brunetti, S., Sagot, M.-F., Lio, P., Crescenzi, P., Fani, R., & Fondi, M. (2015). MeDuSa: a multi-draft based scaffolder. *Bioinformatics*, 31(15):2443-2451. https://doi.org/10.1093/bioinformatics/btv171
2. Chen, K.-T., Shen, H.-T., & Lu, C. L. (2018). Multi-CSAR: a multiple reference-based contig scaffolder using algebraic rearrangements. *BMC Systems Biology*, 12(Suppl 9):139. https://doi.org/10.1186/s12918-018-0654-y
3. English, J., Newberry, F., Hoyles, L., Patrick, S., & Stewart, L. (2023). Genomic analyses of *Bacteroides fragilis*: subdivisions I and II represent distinct species. *Journal of Medical Microbiology*, 72(11):001768. https://doi.org/10.1099/jmm.0.001768
4. Gurevich, A., Saveliev, V., Vyahhi, N., & Tesler, G. (2013). QUAST: quality assessment tool for genome assemblies. *Bioinformatics*, 29(8):1072-1075. https://doi.org/10.1093/bioinformatics/btt086
5. Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2):65-70.
6. Jain, C., Rodriguez-R, L. M., Phillippy, A. M., Konstantinidis, K. T., & Aluru, S. (2018). High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. *Nature Communications*, 9(1):5114. https://doi.org/10.1038/s41467-018-07641-9
7. Kolmogorov, M., Armstrong, J., Raney, B. J., Streeter, I., Dunn, M., Yang, F., Odom, D., Flicek, P., Keane, T. M., Thybert, D., Paten, B., & Pham, S. (2018). Chromosome assembly of large and complex genomes using multiple references. *Genome Research*, 28(11):1720-1732. https://doi.org/10.1101/gr.236273.118
8. Shaw, J., & Yu, Y. W. (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods*, 20(11):1661-1665. https://doi.org/10.1038/s41592-023-02018-3
