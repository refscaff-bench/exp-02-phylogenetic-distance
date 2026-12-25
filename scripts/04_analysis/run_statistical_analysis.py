#!/usr/bin/env python3
"""Non-parametric statistical analysis for exp-02-phylogenetic-distance."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
QUAST_TSV = REPO_ROOT / "results" / "03_scaffolding" / "summary_tables" / "quast_metrics.tsv"
FAIL_TSV = REPO_ROOT / "results" / "03_scaffolding" / "summary_tables" / "failure_audit.tsv"
PANEL_TSV = REPO_ROOT / "results" / "02_panel_construction" / "panel_summary_by_class_tier.tsv"
TARGETS_TSV = REPO_ROOT / "data" / "targets" / "verified_13_targets.tsv"
OUT_DIR = REPO_ROOT / "results" / "summary_tables"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TOOL_MAP = {"medusa": "Medusa", "multicsar": "Multi-CSAR", "ragout": "Ragout"}
TOOLS = ["Medusa", "Multi-CSAR", "Ragout"]


def holm_adjust(pvals):
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        p = pvals[idx]
        if np.isnan(p):
            adj[idx] = np.nan
        else:
            val = min(1.0, (m - rank) * p)
            running_max = max(running_max, val)
            adj[idx] = running_max
    return adj


def paired_wilcoxon_r(x, y):
    """Two-sided paired Wilcoxon signed-rank test + matched-pairs rank-biserial r."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = ~(np.isnan(x) | np.isnan(y))
    x, y = x[mask], y[mask]
    diff = x - y
    nz = diff[diff != 0.0]
    n_pairs = len(x)
    n_nz = len(nz)
    if n_nz == 0:
        return n_pairs, n_nz, np.nan, 1.0, 0.0
    res = stats.wilcoxon(x, y, zero_method="wilcox", alternative="two-sided", method="auto")
    ranks = stats.rankdata(np.abs(nz))
    w_plus = float(np.sum(ranks[nz > 0]))
    w_minus = float(np.sum(ranks[nz < 0]))
    denom = w_plus + w_minus
    r_rb = (w_plus - w_minus) / denom if denom > 0 else 0.0
    return n_pairs, n_nz, float(res.statistic), float(res.pvalue), float(r_rb)


def main():
    quast = pd.read_csv(QUAST_TSV, sep="\t")
    fail = pd.read_csv(FAIL_TSV, sep="\t")
    panel = pd.read_csv(PANEL_TSV, sep="\t")
    targets = pd.read_csv(TARGETS_TSV, sep="\t")

    # Parse class_name and tier
    quast["class_name"] = quast["sample_id"].str.split("__").str[0]
    quast["tier"] = quast["sample_id"].str.split("__").str[1]
    fail["class_name"] = fail["sample_id"].str.split("__").str[0]
    fail["tier"] = fail["sample_id"].str.split("__").str[1]
    fail["assembly"] = fail["scaffolder"].map(TOOL_MAP)

    # Target baselines per class
    tbase = (
        quast[quast["assembly"] == "Target"]
        .drop_duplicates(subset=["class_name"])
        .set_index("class_name")
    )

    # Build complete 78-row master scaffolder table (including Target-fallback for failed Ragout runs)
    rows = []
    for _, fr in fail.iterrows():
        cls = fr["class_name"]
        tier = fr["tier"]
        asm = fr["assembly"]
        status = fr["status"]
        qmatch = quast[(quast["sample_id"] == fr["sample_id"]) & (quast["assembly"] == asm)]
        tb = tbase.loc[cls]
        p_row = panel[(panel["class_name"] == cls) & (panel["tier"] == tier)].iloc[0]
        tgt_row = targets[targets["class_name"] == cls].iloc[0]

        if status == "SUCCESS" and len(qmatch) == 1:
            qr = qmatch.iloc[0]
            au_obs = float(qr["auNGA_norm"])
            nga50_obs = float(qr["NGA50"]) if pd.notna(qr["NGA50"]) else np.nan
            mis_obs = float(qr["misassemblies"])
            gf_obs = float(qr["genome_fraction_pct"])
            ctg_obs = float(qr["contigs"])
            ns_obs = float(qr["ns_per_100kbp"])
            tlen_obs = float(qr["total_length"])
            is_noop = (
                (ctg_obs == float(tb["contigs"]))
                and (abs(au_obs - float(tb["auNGA_norm"])) < 1e-9)
                and (mis_obs == float(tb["misassemblies"]))
            )
            au_itt, mis_itt, gf_itt, ctg_itt, ns_itt = au_obs, mis_obs, gf_obs, ctg_obs, ns_obs
        else:
            au_obs = nga50_obs = mis_obs = gf_obs = ctg_obs = ns_obs = tlen_obs = np.nan
            is_noop = False
            # Intent-to-treat fallback to unscaffolded Target draft
            au_itt = float(tb["auNGA_norm"])
            mis_itt = float(tb["misassemblies"])
            gf_itt = float(tb["genome_fraction_pct"])
            ctg_itt = float(tb["contigs"])
            ns_itt = float(tb["ns_per_100kbp"])

        rows.append({
            "class_name": cls,
            "phylum": tgt_row["phylum"],
            "target_species": tgt_row["species_name"],
            "cohort_flag": p_row["cohort_flag"],
            "tier": tier,
            "scaffolder": asm,
            "status": status,
            "is_noop": is_noop,
            "wall_seconds": float(fr["wall_seconds"]),
            "draft_seqs": int(tb["contigs"]),
            "draft_bp": float(tb["total_length"]),
            "target_auNGA_norm": float(tb["auNGA_norm"]),
            "target_misassemblies": float(tb["misassemblies"]),
            "target_gf_pct": float(tb["genome_fraction_pct"]),
            "target_ns_per_100kbp": float(tb["ns_per_100kbp"]),
            "fastani_med_ani": float(p_row["fastani_med_ani"]),
            "fastani_med_af": float(p_row["fastani_med_af"]),
            "skani_detected_count": int(p_row["skani_detected_count"]),
            "skani_med_ani": float(p_row["skani_med_ani"]) if pd.notna(p_row["skani_med_ani"]) else np.nan,
            "auNGA_norm": au_obs,
            "auNGA_norm_itt": au_itt,
            "delta_auNGA_vs_target": au_obs - float(tb["auNGA_norm"]) if pd.notna(au_obs) else np.nan,
            "delta_auNGA_vs_target_itt": au_itt - float(tb["auNGA_norm"]),
            "NGA50": nga50_obs,
            "misassemblies": mis_obs,
            "misassemblies_itt": mis_itt,
            "delta_mis_vs_target": mis_obs - float(tb["misassemblies"]) if pd.notna(mis_obs) else np.nan,
            "delta_mis_vs_target_itt": mis_itt - float(tb["misassemblies"]),
            "genome_fraction_pct": gf_obs,
            "genome_fraction_pct_itt": gf_itt,
            "delta_gf_vs_target": gf_obs - float(tb["genome_fraction_pct"]) if pd.notna(gf_obs) else np.nan,
            "contigs": ctg_obs,
            "contigs_itt": ctg_itt,
            "contig_reduction_pct": (1.0 - ctg_obs / float(tb["contigs"])) * 100.0 if pd.notna(ctg_obs) else np.nan,
            "ns_per_100kbp": ns_obs,
            "ns_per_100kbp_itt": ns_itt,
            "total_length": tlen_obs,
        })

    master = pd.DataFrame(rows)
    master.to_csv(OUT_DIR / "master_benchmark_results.tsv", sep="\t", index=False)

    # 1. Descriptive medians & IQRs by Cohort x Tier x Scaffolder
    desc_rows = []
    for cohort_name, sub_all in [
        ("true_cross_sp_12", master[master["cohort_flag"] == "true_cross_species"]),
        ("all_13", master),
    ]:
        for tier in ("SAME_SP", "DIFF_SP"):
            sub_t = sub_all[sub_all["tier"] == tier]
            # Target baseline row
            t_unique = sub_t.drop_duplicates(subset=["class_name"])
            desc_rows.append({
                "cohort": cohort_name, "tier": tier, "assembly": "Target",
                "n_total": len(t_unique), "n_success": len(t_unique), "n_noop": 0,
                "auNGA_norm_med": t_unique["target_auNGA_norm"].median(),
                "auNGA_norm_iqr": t_unique["target_auNGA_norm"].quantile(0.75) - t_unique["target_auNGA_norm"].quantile(0.25),
                "auNGA_norm_itt_med": t_unique["target_auNGA_norm"].median(),
                "mis_med": t_unique["target_misassemblies"].median(),
                "mis_iqr": t_unique["target_misassemblies"].quantile(0.75) - t_unique["target_misassemblies"].quantile(0.25),
                "gf_med": t_unique["target_gf_pct"].median(),
                "gf_min": t_unique["target_gf_pct"].min(),
                "ns_med": t_unique["target_ns_per_100kbp"].median(),
                "wall_med_s": 0.0,
            })
            for tool in TOOLS:
                st = sub_t[sub_t["scaffolder"] == tool]
                ok = st[st["status"] == "SUCCESS"]
                desc_rows.append({
                    "cohort": cohort_name, "tier": tier, "assembly": tool,
                    "n_total": len(st), "n_success": len(ok), "n_noop": int(ok["is_noop"].sum()),
                    "auNGA_norm_med": ok["auNGA_norm"].median(),
                    "auNGA_norm_iqr": ok["auNGA_norm"].quantile(0.75) - ok["auNGA_norm"].quantile(0.25),
                    "auNGA_norm_itt_med": st["auNGA_norm_itt"].median(),
                    "mis_med": ok["misassemblies"].median(),
                    "mis_iqr": ok["misassemblies"].quantile(0.75) - ok["misassemblies"].quantile(0.25),
                    "gf_med": ok["genome_fraction_pct"].median(),
                    "gf_min": ok["genome_fraction_pct"].min(),
                    "ns_med": ok["ns_per_100kbp"].median(),
                    "wall_med_s": st["wall_seconds"].median(),
                })
    desc_df = pd.DataFrame(desc_rows)
    desc_df.to_csv(OUT_DIR / "descriptive_summary.tsv", sep="\t", index=False)

    # 2. Paired Wilcoxon: SAME_SP vs DIFF_SP within each tool
    w_tier_rows = []
    for cohort_name, sub_all in [
        ("true_cross_sp_12", master[master["cohort_flag"] == "true_cross_species"]),
        ("all_13", master),
    ]:
        for metric, col_obs, col_itt in [
            ("auNGA_norm", "auNGA_norm", "auNGA_norm_itt"),
            ("misassemblies", "misassemblies", "misassemblies_itt"),
            ("genome_fraction_pct", "genome_fraction_pct", "genome_fraction_pct_itt"),
            ("ns_per_100kbp", "ns_per_100kbp", "ns_per_100kbp_itt"),
        ]:
            tmp_rows = []
            for tool in TOOLS:
                s = sub_all[(sub_all["scaffolder"] == tool) & (sub_all["tier"] == "SAME_SP")].set_index("class_name")
                d = sub_all[(sub_all["scaffolder"] == tool) & (sub_all["tier"] == "DIFF_SP")].set_index("class_name")
                common = sorted(s.index.intersection(d.index))
                for mode, col in [("available_case", col_obs), ("target_fallback_itt", col_itt)]:
                    if tool != "Ragout" and mode == "target_fallback_itt":
                        continue
                    x = d.loc[common, col].values
                    y = s.loc[common, col].values
                    n_p, n_nz, stat_w, pval, r_rb = paired_wilcoxon_r(x, y)
                    diff_med = float(np.nanmedian(x - y))
                    tmp_rows.append({
                        "cohort": cohort_name, "comparison": "DIFF_SP_vs_SAME_SP",
                        "metric": metric, "scaffolder": tool, "ragout_mode": mode,
                        "n_pairs": n_p, "n_nonzero": n_nz,
                        "median_same": float(np.nanmedian(y)), "median_diff": float(np.nanmedian(x)),
                        "median_delta": diff_med, "wilcoxon_W": stat_w, "p_raw": pval, "rank_biserial_r": r_rb,
                    })
            # Holm-adjust across the 3 primary tools (using ITT for Ragout as primary; available_case separately)
            prim_idx = [i for i, r in enumerate(tmp_rows) if not (r["scaffolder"] == "Ragout" and r["ragout_mode"] == "available_case")]
            prim_p = [tmp_rows[i]["p_raw"] for i in prim_idx]
            prim_adj = holm_adjust(prim_p)
            for idx, padj in zip(prim_idx, prim_adj):
                tmp_rows[idx]["p_adj_holm"] = padj
            for r in tmp_rows:
                if "p_adj_holm" not in r:
                    r["p_adj_holm"] = np.nan
            w_tier_rows.extend(tmp_rows)
    w_tier_df = pd.DataFrame(w_tier_rows)
    w_tier_df.to_csv(OUT_DIR / "wilcoxon_tier_shift.tsv", sep="\t", index=False)

    # 3. Net Utility: Scaffolder vs Target baseline within each Tier
    util_rows = []
    for cohort_name, sub_all in [
        ("true_cross_sp_12", master[master["cohort_flag"] == "true_cross_species"]),
        ("all_13", master),
    ]:
        for tier in ("SAME_SP", "DIFF_SP"):
            for metric, col_obs, col_itt, tcol in [
                ("auNGA_norm", "auNGA_norm", "auNGA_norm_itt", "target_auNGA_norm"),
                ("misassemblies", "misassemblies", "misassemblies_itt", "target_misassemblies"),
                ("genome_fraction_pct", "genome_fraction_pct", "genome_fraction_pct_itt", "target_gf_pct"),
            ]:
                tmp = []
                for tool in TOOLS:
                    st = sub_all[(sub_all["scaffolder"] == tool) & (sub_all["tier"] == tier)]
                    for mode, col in [("available_case", col_obs), ("target_fallback_itt", col_itt)]:
                        if tool != "Ragout" and mode == "target_fallback_itt":
                            continue
                        x = st[col].values
                        y = st[tcol].values
                        n_p, n_nz, stat_w, pval, r_rb = paired_wilcoxon_r(x, y)
                        n_improve = int(np.sum((x > y) if metric != "misassemblies" else (x < y)))
                        n_worse = int(np.sum((x < y) if metric != "misassemblies" else (x > y)))
                        tmp.append({
                            "cohort": cohort_name, "tier": tier, "metric": metric,
                            "scaffolder": tool, "ragout_mode": mode,
                            "n_pairs": n_p, "n_nonzero": n_nz, "n_better": n_improve, "n_worse": n_worse,
                            "median_delta_vs_target": float(np.nanmedian(x - y)),
                            "wilcoxon_W": stat_w, "p_raw": pval, "rank_biserial_r": r_rb,
                        })
                prim_idx = [i for i, r in enumerate(tmp) if not (r["scaffolder"] == "Ragout" and r["ragout_mode"] == "available_case")]
                prim_adj = holm_adjust([tmp[i]["p_raw"] for i in prim_idx])
                for idx, padj in zip(prim_idx, prim_adj):
                    tmp[idx]["p_adj_holm"] = padj
                for r in tmp:
                    if "p_adj_holm" not in r:
                        r["p_adj_holm"] = np.nan
                util_rows.extend(tmp)
    util_df = pd.DataFrame(util_rows)
    util_df.to_csv(OUT_DIR / "wilcoxon_vs_target_utility.tsv", sep="\t", index=False)

    # 4. Cross-Tool Friedman + Kendall's W + Pairwise Post-Hoc within each Tier
    fried_rows = []
    posthoc_rows = []
    for cohort_name, sub_all in [
        ("true_cross_sp_12", master[master["cohort_flag"] == "true_cross_species"]),
        ("all_13", master),
    ]:
        for tier in ("SAME_SP", "DIFF_SP"):
            sub_t = sub_all[sub_all["tier"] == tier]
            for metric, col in [
                ("auNGA_norm_itt", "auNGA_norm_itt"),
                ("misassemblies_itt", "misassemblies_itt"),
                ("genome_fraction_pct_itt", "genome_fraction_pct_itt"),
                ("wall_seconds", "wall_seconds"),
            ]:
                piv = sub_t.pivot(index="class_name", columns="scaffolder", values=col)[TOOLS].dropna()
                n_blk = len(piv)
                k_tr = len(TOOLS)
                stat_f, p_f = stats.friedmanchisquare(piv["Medusa"], piv["Multi-CSAR"], piv["Ragout"])
                kendall_w = float(stat_f / (n_blk * (k_tr - 1)))
                fried_rows.append({
                    "cohort": cohort_name, "tier": tier, "metric": metric,
                    "n_classes": n_blk, "friedman_chi2": float(stat_f),
                    "p_value": float(p_f), "kendalls_W": kendall_w,
                })
                pair_tmp = []
                for a, b in [("Multi-CSAR", "Medusa"), ("Multi-CSAR", "Ragout"), ("Medusa", "Ragout")]:
                    n_p, n_nz, stat_w, pval, r_rb = paired_wilcoxon_r(piv[a].values, piv[b].values)
                    pair_tmp.append({
                        "cohort": cohort_name, "tier": tier, "metric": metric,
                        "tool_a": a, "tool_b": b, "n_pairs": n_p,
                        "med_a": float(np.median(piv[a])), "med_b": float(np.median(piv[b])),
                        "wilcoxon_W": stat_w, "p_raw": pval, "rank_biserial_r": r_rb,
                    })
                adjs = holm_adjust([r["p_raw"] for r in pair_tmp])
                for r, padj in zip(pair_tmp, adjs):
                    r["p_adj_holm"] = padj
                posthoc_rows.extend(pair_tmp)

    fried_df = pd.DataFrame(fried_rows)
    posthoc_df = pd.DataFrame(posthoc_rows)
    fried_df.to_csv(OUT_DIR / "friedman_cross_tool.tsv", sep="\t", index=False)
    posthoc_df.to_csv(OUT_DIR / "posthoc_cross_tool_wilcoxon.tsv", sep="\t", index=False)

    # 5. Continuous Dose-Response Spearman Correlations (on DIFF_SP panels + pooled 26 panels)
    sp_rows = []
    for scope_name, sub in [
        ("DIFF_SP_all_13", master[master["tier"] == "DIFF_SP"]),
        ("DIFF_SP_true_12", master[(master["tier"] == "DIFF_SP") & (master["cohort_flag"] == "true_cross_species")]),
        ("POOLED_all_26", master),
    ]:
        for tool in TOOLS:
            st = sub[sub["scaffolder"] == tool]
            for cov in ("fastani_med_ani", "fastani_med_af", "draft_seqs"):
                for outcome in ("auNGA_norm_itt", "delta_auNGA_vs_target_itt", "delta_mis_vs_target_itt", "delta_gf_vs_target"):
                    df_xy = st[[cov, outcome]].dropna()
                    if len(df_xy) < 4:
                        continue
                    rho, pval = stats.spearmanr(df_xy[cov], df_xy[outcome])
                    sp_rows.append({
                        "scope": scope_name, "scaffolder": tool,
                        "covariate": cov, "outcome": outcome,
                        "n": len(df_xy), "spearman_rho": float(rho), "p_raw": float(pval),
                    })
    sp_df = pd.DataFrame(sp_rows)
    sp_df.to_csv(OUT_DIR / "spearman_dose_response.tsv", sep="\t", index=False)

    # Print concise terminal report
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 180)
    print("=== 1. DESCRIPTIVE MEDIANS (true_cross_sp_12) ===")
    print(desc_df[desc_df["cohort"] == "true_cross_sp_12"].round(4).to_string(index=False))

    print("\n=== 2. WILCOXON TIER SHIFT: DIFF_SP vs SAME_SP (true_cross_sp_12) ===")
    cols_w = ["metric", "scaffolder", "ragout_mode", "n_pairs", "median_same", "median_diff", "median_delta", "p_raw", "p_adj_holm", "rank_biserial_r"]
    print(w_tier_df[w_tier_df["cohort"] == "true_cross_sp_12"][cols_w].round(5).to_string(index=False))

    print("\n=== 3. NET UTILITY vs TARGET ON DIFF_SP (true_cross_sp_12) ===")
    cols_u = ["metric", "scaffolder", "ragout_mode", "n_pairs", "n_better", "n_worse", "median_delta_vs_target", "p_raw", "p_adj_holm", "rank_biserial_r"]
    print(util_df[(util_df["cohort"] == "true_cross_sp_12") & (util_df["tier"] == "DIFF_SP")][cols_u].round(5).to_string(index=False))

    print("\n=== 4. FRIEDMAN CROSS-TOOL (true_cross_sp_12) ===")
    print(fried_df[fried_df["cohort"] == "true_cross_sp_12"].round(5).to_string(index=False))

    print("\n=== 5. CROSS-TOOL POST-HOC ON DIFF_SP (true_cross_sp_12) ===")
    print(posthoc_df[(posthoc_df["cohort"] == "true_cross_sp_12") & (posthoc_df["tier"] == "DIFF_SP")].round(5).to_string(index=False))

    print("\n=== 6. SPEARMAN DOSE-RESPONSE (DIFF_SP_all_13 & POOLED_all_26, p < 0.10) ===")
    print(sp_df[(sp_df["scope"].isin(["DIFF_SP_all_13", "POOLED_all_26"])) & (sp_df["p_raw"] < 0.10)].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
