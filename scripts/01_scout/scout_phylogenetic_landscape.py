#!/usr/bin/env python3
"""Empirical ANI Landscape Scout for exp-02-phylogenetic-distance.

Deterministic (seed=42) metadata pool audit, compact scout genome download
(with read-only symlink reuse from exp-01 panels), and multi-tool genomic
distance profiling (skani standard, skani --slow, fastANI --minFraction 0.0)
across all 13 locked bacterial Classes.

Python 3.11 compatible (no backslashes inside f-strings).
"""

from __future__ import annotations

import concurrent.futures
import csv
import gzip
import json
import logging
import os
import random
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

# ---------------------------------------------------------------------------
# Constants & Paths
# ---------------------------------------------------------------------------
EXP02_DIR = Path(__file__).resolve().parents[2]
FINALIZED_REPO = EXP02_DIR.parent
EXP01_DIR = FINALIZED_REPO / "exp-01-reference-count"

VERIFIED_TARGETS_TSV = EXP02_DIR / "data" / "targets" / "verified_13_targets.tsv"
EXP01_META_SUMMARY_TSV = (
    EXP01_DIR / "results" / "02_reference_selection" / "metadata_screening_summary.tsv"
)
EXP01_PANELS_DIR = EXP01_DIR / "data" / "references" / "panels"
GT_DIR = EXP02_DIR / "data" / "targets" / "ground_truth"
ASSEMBLY_SUMMARY_TXT = EXP02_DIR / "data" / "raw" / "ncbi" / "assembly_summary_genbank.txt"
TAXONOMY_DIR = EXP02_DIR / "data" / "raw" / "ncbi" / "taxonomy"
SCOUT_GENOMES_DIR = EXP02_DIR / "data" / "raw" / "scout_genomes"
RESULTS_DIR = EXP02_DIR / "results" / "01_scout"

TMPDIR = Path(tempfile.gettempdir())

RANDOM_SEED = 42
MAX_DL_WORKERS = 6
MAX_RETRIES = 3
RETRY_BACKOFFS = (2, 5, 10)
MIN_FASTA_BP = 50_000
DISTANCE_THREADS = 8

GOOD_LEVELS = frozenset({"Complete Genome", "Chromosome"})
MIN_CONTIGS = 1
MAX_CONTIGS = 10
LEN_RATIO_MIN = 0.70
LEN_RATIO_MAX = 1.30
CLASS_OVERRIDES = {"Mycoplasmatota": "Mollicutes"}

EXCL_REFSEQ_RE = re.compile(r"metagenome|contaminated", re.IGNORECASE)
NAMED_EXCLUDE_RE = re.compile(
    r"(^|\s)sp\.|\bspp\.|^uncultured|unclassified|metagenome|\bbacterium\b|\bcf\.|\baff\.",
    re.IGNORECASE,
)
EXP01_STAGED_RE = re.compile(r"^ref_\d+_(GC[AF]_\d+\.\d+)\.fna$")

BFRAG_BASE_ACC = "GCA_000724665"
BFRAG_EXTRA_TIER_A = 50
TIER_B1_LOW_SP_THRESHOLD = 15
TIER_B1_EXPAND_CAP = 20
CROSS_GENUS_TARGET_N = 10


def setup_logger() -> logging.Logger:
    logger = logging.getLogger("scout_phylo")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)-7s] %(message)s", "%Y-%m-%d %H:%M:%S")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    return logger


def norm_meta(val: str | None) -> str:
    v = (val or "").strip()
    return "" if v.lower() == "na" else v


def base_prefix(acc: str) -> str:
    return acc.strip().split(".")[0]


def parse_pos_int(raw: str) -> int:
    s = raw.strip()
    if s.isdigit():
        val = int(s)
        return val if val > 0 else -1
    return -1


def ftp_to_https_fna_gz(ftp_path: str) -> str:
    url = ftp_path.strip().rstrip("/")
    if url.startswith("ftp://"):
        url = "https://" + url[6:]
    asm_dir = url.rsplit("/", 1)[-1]
    return f"{url}/{asm_dir}_genomic.fna.gz"


# ---------------------------------------------------------------------------
# Loading Targets & exp-01 Panel Index
# ---------------------------------------------------------------------------
def load_targets(logger: logging.Logger) -> list[dict[str, Any]]:
    with VERIFIED_TARGETS_TSV.open(newline="") as fh:
        verified_rows = list(csv.DictReader(fh, delimiter="\t"))
    with EXP01_META_SUMMARY_TSV.open(newline="") as fh:
        meta_rows = list(csv.DictReader(fh, delimiter="\t"))

    if len(verified_rows) != 13:
        raise ValueError(f"Expected 13 rows in verified_13_targets.tsv, got {len(verified_rows)}")
    if len(meta_rows) != 13:
        raise ValueError(f"Expected 13 rows in metadata_screening_summary.tsv, got {len(meta_rows)}")

    meta_by_base = {r["base_accession"].strip(): r for r in meta_rows}
    targets: list[dict[str, Any]] = []
    for vr in verified_rows:
        tb = vr["base_accession"].strip()
        if tb not in meta_by_base:
            raise ValueError(f"Target {tb} missing from exp-01 metadata_screening_summary.tsv")
        mr = meta_by_base[tb]
        gt_bp_raw = norm_meta(vr.get("fasta_gt_bp")) or norm_meta(vr.get("gt_bp"))
        gt_bp = int(gt_bp_raw)
        if vr["gt_accession"].strip() != mr["gt_accession"].strip():
            raise ValueError(f"GT accession mismatch for {tb}")

        draft_bp_proj = norm_meta(mr.get("draft_bioproject"))
        gt_bp_proj = norm_meta(mr.get("gt_bioproject"))
        draft_bs = norm_meta(mr.get("draft_biosample"))
        gt_bs = norm_meta(mr.get("gt_biosample"))
        gt_paired = norm_meta(mr.get("gt_paired_asm"))

        paired_bases: set[str] = set()
        if gt_paired:
            paired_bases.add(base_prefix(gt_paired))
        if tb.startswith("GCA_"):
            paired_bases.add("GCF_" + tb[4:])
        elif tb.startswith("GCF_"):
            paired_bases.add("GCA_" + tb[4:])

        gt_fasta = GT_DIR / f"{vr['gt_accession'].strip()}.fna"
        if not gt_fasta.is_file():
            raise FileNotFoundError(f"Missing GT FASTA: {gt_fasta}")

        targets.append({
            "phylum": vr["phylum"].strip(),
            "class_name": vr["class_name"].strip(),
            "family_name": vr["family"].strip(),
            "genus_name": vr["genus"].strip(),
            "species_name": vr["species_name"].strip(),
            "species_taxid": int(mr["species_taxid"].strip()),
            "base_accession": tb,
            "draft_accession": vr["draft_accession"].strip(),
            "gt_accession": vr["gt_accession"].strip(),
            "gt_fasta": gt_fasta,
            "gt_bp": gt_bp,
            "draft_bioproject": draft_bp_proj,
            "gt_bioproject": gt_bp_proj,
            "bioprojects": {x for x in (draft_bp_proj, gt_bp_proj) if x},
            "draft_biosample": draft_bs,
            "gt_biosample": gt_bs,
            "biosamples": {x for x in (draft_bs, gt_bs) if x},
            "gt_paired_asm": gt_paired,
            "paired_bases": paired_bases,
            "exp01_clean_pool_size": int(mr["clean_pool_size"].strip()),
        })

    targets.sort(key=lambda t: (t["phylum"], t["class_name"], t["genus_name"]))
    logger.info("Loaded %d verified targets (cross-checked with exp-01 metadata summary).", len(targets))
    return targets


def index_exp01_panels(logger: logging.Logger) -> tuple[dict[str, Path], list[str]]:
    acc_to_path: dict[str, Path] = {}
    bfrag_panel_accs: list[str] = []
    if not EXP01_PANELS_DIR.is_dir():
        logger.warning("exp-01 panels dir not found: %s", EXP01_PANELS_DIR)
        return acc_to_path, bfrag_panel_accs
    for target_dir in sorted(EXP01_PANELS_DIR.iterdir()):
        if not target_dir.is_dir():
            continue
        is_bfrag = target_dir.name == BFRAG_BASE_ACC
        for p in sorted(target_dir.glob("*.fna")):
            m = EXP01_STAGED_RE.match(p.name)
            if not m or p.stat().st_size == 0:
                continue
            acc = m.group(1)
            acc_to_path[acc] = p
            if is_bfrag:
                bfrag_panel_accs.append(acc)
    logger.info(
        "Indexed %d exp-01 panel FASTAs (%d for B. fragilis %s).",
        len(acc_to_path),
        len(bfrag_panel_accs),
        BFRAG_BASE_ACC,
    )
    return acc_to_path, bfrag_panel_accs


# ---------------------------------------------------------------------------
# Taxonomy Loader & Resolver
# ---------------------------------------------------------------------------
def load_taxonomy(logger: logging.Logger) -> dict[str, Any]:
    merged: dict[int, int] = {}
    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    sci_name: dict[int, str] = {}

    t0 = time.time()
    with (TAXONOMY_DIR / "merged.dmp").open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("|")
            if len(parts) >= 2:
                a, b = parts[0].strip(), parts[1].strip()
                if a.isdigit() and b.isdigit():
                    merged[int(a)] = int(b)

    with (TAXONOMY_DIR / "nodes.dmp").open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("|")
            if len(parts) >= 3:
                tid_s, pid_s, r_s = parts[0].strip(), parts[1].strip(), parts[2].strip().lower()
                if tid_s.isdigit() and pid_s.isdigit():
                    tid = int(tid_s)
                    parent[tid] = int(pid_s)
                    rank[tid] = r_s

    with (TAXONOMY_DIR / "names.dmp").open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if "scientific name" not in line:
                continue
            parts = line.split("|")
            if len(parts) >= 4 and parts[3].strip() == "scientific name":
                tid_s = parts[0].strip()
                if tid_s.isdigit():
                    sci_name[int(tid_s)] = parts[1].strip()

    logger.info(
        "Loaded taxdump in %.1fs: %d nodes, %d merged, %d scientific names.",
        time.time() - t0,
        len(parent),
        len(merged),
        len(sci_name),
    )

    resolve_cache: dict[tuple[int, int], tuple[Any, ...]] = {}
    named_cache: dict[int, bool] = {}

    def resolve_lineage(raw_tid: int, raw_sp_tid: int) -> tuple[Any, ...]:
        key = (raw_tid, raw_sp_tid)
        cached = resolve_cache.get(key)
        if cached is not None:
            return cached

        tid = merged.get(raw_tid, raw_tid) if raw_tid > 0 else -1
        sp_tid: int | None = None
        gen_tid: int | None = None
        fam_tid: int | None = None
        ord_tid: int | None = None
        cls_tid: int | None = None
        phy_tid: int | None = None
        dom_tid: int | None = None

        cur = tid
        seen: set[int] = set()
        while cur > 1 and cur not in seen:
            seen.add(cur)
            r = rank.get(cur, "")
            if r == "species" and sp_tid is None:
                sp_tid = cur
            elif r == "genus" and gen_tid is None:
                gen_tid = cur
            elif r == "family" and fam_tid is None:
                fam_tid = cur
            elif r == "order" and ord_tid is None:
                ord_tid = cur
            elif r == "class" and cls_tid is None:
                cls_tid = cur
            elif r == "phylum" and phy_tid is None:
                phy_tid = cur
            elif r in ("domain", "superkingdom") and dom_tid is None:
                dom_tid = cur
            nxt = parent.get(cur, 0)
            if nxt == cur:
                break
            cur = nxt

        if sp_tid is None and raw_sp_tid > 0:
            fb = merged.get(raw_sp_tid, raw_sp_tid)
            if rank.get(fb) == "species":
                sp_tid = fb
                cur = fb
                seen_fb: set[int] = set()
                while cur > 1 and cur not in seen_fb:
                    seen_fb.add(cur)
                    r = rank.get(cur, "")
                    if r == "genus" and gen_tid is None:
                        gen_tid = cur
                    elif r == "family" and fam_tid is None:
                        fam_tid = cur
                    elif r == "order" and ord_tid is None:
                        ord_tid = cur
                    elif r == "class" and cls_tid is None:
                        cls_tid = cur
                    elif r == "phylum" and phy_tid is None:
                        phy_tid = cur
                    elif r in ("domain", "superkingdom") and dom_tid is None:
                        dom_tid = cur
                    nxt = parent.get(cur, 0)
                    if nxt == cur:
                        break
                    cur = nxt

        phy_name = sci_name.get(phy_tid, "") if phy_tid is not None else ""
        if cls_tid is not None:
            cls_name = sci_name.get(cls_tid, "")
            cls_key = f"taxid:{cls_tid}"
        elif phy_name in CLASS_OVERRIDES:
            cls_name = CLASS_OVERRIDES[phy_name]
            cls_key = f"override:{cls_name}"
        else:
            cls_name = ""
            cls_key = ""

        res = (sp_tid, gen_tid, fam_tid, ord_tid, cls_key, cls_name, phy_tid, dom_tid)
        resolve_cache[key] = res
        return res

    def is_named_species(sp_tid: int | None) -> bool:
        if sp_tid is None:
            return False
        cached = named_cache.get(sp_tid)
        if cached is not None:
            return cached
        nm = sci_name.get(sp_tid, "")
        val = bool(nm) and (NAMED_EXCLUDE_RE.search(nm) is None)
        named_cache[sp_tid] = val
        return val

    return {
        "merged": merged,
        "parent": parent,
        "rank": rank,
        "sci_name": sci_name,
        "resolve_lineage": resolve_lineage,
        "is_named_species": is_named_species,
    }


# ---------------------------------------------------------------------------
# Stream assembly_summary_genbank.txt
# ---------------------------------------------------------------------------
def stream_hq_bacteria(
    targets: list[dict[str, Any]],
    tax: dict[str, Any],
    logger: logging.Logger,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    resolve_lineage = tax["resolve_lineage"]
    sci_name = tax["sci_name"]
    merged = tax["merged"]

    gt_acc_to_target = {t["gt_accession"]: t for t in targets}
    target_sp_taxids = {t["species_taxid"] for t in targets}
    gt_verified: set[str] = set()
    skipped_target_sp_ftp = Counter()
    skipped_target_sp_dom = Counter()

    t0 = time.time()
    n_total = 0
    n_hq_bact = 0
    n_hq_missing_ftp = 0
    n_hq_non_bact = 0
    records: list[dict[str, Any]] = []
    cand_by_acc: dict[str, dict[str, Any]] = {}

    with ASSEMBLY_SUMMARY_TXT.open("r", encoding="utf-8", errors="replace") as fh:
        header: list[str] | None = None
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").rstrip("\r\n").split("\t")
                break
        if header is None:
            raise RuntimeError("Header not found in assembly_summary_genbank.txt")

        col = {name: i for i, name in enumerate(header)}
        i_acc = col["assembly_accession"]
        i_bp = col["bioproject"]
        i_bs = col["biosample"]
        i_tid = col["taxid"]
        i_stid = col["species_taxid"]
        i_org = col["organism_name"]
        i_ver = col["version_status"]
        i_lvl = col["assembly_level"]
        i_paired = col["gbrs_paired_asm"]
        i_ftp = col["ftp_path"]
        i_excl = col["excluded_from_refseq"]
        i_gsz = col["genome_size"]
        i_ctg = col["contig_count"]
        min_cols = max(i_acc, i_bp, i_bs, i_tid, i_stid, i_ver, i_lvl, i_paired, i_ftp, i_excl, i_gsz, i_ctg) + 1

        for line in fh:
            if not line.strip():
                continue
            n_total += 1
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < min_cols:
                continue

            acc = parts[i_acc].strip()
            if acc in gt_acc_to_target:
                t = gt_acc_to_target[acc]
                gt_verified.add(t["base_accession"])
                obs_sp = parse_pos_int(parts[i_stid])
                obs_bp = norm_meta(parts[i_bp])
                obs_bs = norm_meta(parts[i_bs])
                obs_pair = norm_meta(parts[i_paired])
                if obs_sp != t["species_taxid"]:
                    raise ValueError(f"{acc} species_taxid mismatch: {obs_sp} vs {t['species_taxid']}")
                if obs_bp != t["gt_bioproject"]:
                    raise ValueError(f"{acc} gt_bioproject mismatch: {obs_bp} vs {t['gt_bioproject']}")
                if obs_bs != t["gt_biosample"]:
                    raise ValueError(f"{acc} gt_biosample mismatch: {obs_bs} vs {t['gt_biosample']}")
                if obs_pair != t["gt_paired_asm"]:
                    raise ValueError(f"{acc} gt_paired_asm mismatch: {obs_pair} vs {t['gt_paired_asm']}")
                # Attach exact GT taxonomy lineage
                sp_l, gen_l, fam_l, ord_l, cls_k, cls_n, phy_l, dom_l = resolve_lineage(
                    parse_pos_int(parts[i_tid]), obs_sp
                )
                t["sp_tid"] = sp_l
                t["gen_tid"] = gen_l
                t["fam_tid"] = fam_l
                t["ord_tid"] = ord_l
                t["cls_key"] = cls_k
                t["cls_name_resolved"] = cls_n
                t["phy_tid"] = phy_l
                t["dom_tid"] = dom_l

            if parts[i_ver] != "latest":
                continue
            asm_lvl = parts[i_lvl]
            if asm_lvl not in GOOD_LEVELS:
                continue
            ctg = parse_pos_int(parts[i_ctg])
            if not (MIN_CONTIGS <= ctg <= MAX_CONTIGS):
                continue
            excl = norm_meta(parts[i_excl])
            if excl and EXCL_REFSEQ_RE.search(excl):
                continue
            ref_bp = parse_pos_int(parts[i_gsz])
            if ref_bp <= 0:
                continue

            raw_tid = parse_pos_int(parts[i_tid])
            raw_stid = parse_pos_int(parts[i_stid])
            remapped_stid = merged.get(raw_stid, raw_stid) if raw_stid > 0 else -1

            ftp_path = norm_meta(parts[i_ftp])
            if not ftp_path:
                n_hq_missing_ftp += 1
                if remapped_stid in target_sp_taxids:
                    skipped_target_sp_ftp[remapped_stid] += 1
                continue

            sp_tid, gen_tid, fam_tid, ord_tid, cls_key, cls_name, phy_tid, dom_tid = resolve_lineage(
                raw_tid, raw_stid
            )
            dom_name = sci_name.get(dom_tid, "") if dom_tid is not None else ""
            if dom_tid != 2 and dom_name != "Bacteria":
                n_hq_non_bact += 1
                if remapped_stid in target_sp_taxids:
                    skipped_target_sp_dom[remapped_stid] += 1
                continue

            paired_asm = norm_meta(parts[i_paired])
            rec = {
                "acc": acc,
                "base_acc": base_prefix(acc),
                "paired_base": base_prefix(paired_asm) if paired_asm else "",
                "bioproject": norm_meta(parts[i_bp]),
                "biosample": norm_meta(parts[i_bs]),
                "asm_level": asm_lvl,
                "contigs": ctg,
                "ref_bp": ref_bp,
                "ftp_path": ftp_path,
                "sp_tid": sp_tid,
                "gen_tid": gen_tid,
                "fam_tid": fam_tid,
                "ord_tid": ord_tid,
                "cls_key": cls_key,
                "cls_name": cls_name,
                "phy_tid": phy_tid,
                "org_name": parts[i_org].strip(),
            }
            records.append(rec)
            cand_by_acc[acc] = rec
            n_hq_bact += 1

    if len(gt_verified) != len(targets):
        missing = sorted(set(t["base_accession"] for t in targets) - gt_verified)
        raise RuntimeError(f"Missing GT accessions in assembly summary: {missing}")

    logger.info(
        "Streamed %d rows in %.1fs -> %d HQ bacterial assemblies (skipped %d missing ftp, %d non-Bacteria).",
        n_total,
        time.time() - t0,
        n_hq_bact,
        n_hq_missing_ftp,
        n_hq_non_bact,
    )
    if skipped_target_sp_ftp or skipped_target_sp_dom:
        logger.info(
            "Target-species HQ skipped: ftp=%s dom=%s",
            dict(skipped_target_sp_ftp),
            dict(skipped_target_sp_dom),
        )
    return records, cand_by_acc


# ---------------------------------------------------------------------------
# Candidate Pool Audit & Scout Selection
# ---------------------------------------------------------------------------
def passes_anti_leakage_and_len(c: dict[str, Any], t: dict[str, Any]) -> bool:
    tb = t["base_accession"]
    paired_bases = t["paired_bases"]
    cb = c["base_acc"]
    if cb == tb:
        return False
    if cb in paired_bases:
        return False
    cp = c["paired_base"]
    if cp and (cp == tb or cp in paired_bases):
        return False
    cbp = c["bioproject"]
    if cbp and cbp in t["bioprojects"]:
        return False
    cbs = c["biosample"]
    if cbs and cbs in t["biosamples"]:
        return False
    ratio = c["ref_bp"] / t["gt_bp"]
    return LEN_RATIO_MIN <= ratio <= LEN_RATIO_MAX


def rep_sort_key(c: dict[str, Any], gt_bp: int) -> tuple[int, int, int, str]:
    return (
        0 if c["asm_level"] == "Complete Genome" else 1,
        c["contigs"],
        abs(c["ref_bp"] - gt_bp),
        c["acc"],
    )


def audit_and_select(
    targets: list[dict[str, Any]],
    records: list[dict[str, Any]],
    tax: dict[str, Any],
    bfrag_panel_accs: list[str],
    logger: logging.Logger,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], dict[str, dict[int, int]]]:
    sci_name = tax["sci_name"]
    is_named = tax["is_named_species"]

    by_sp: dict[int, list[dict[str, Any]]] = defaultdict(list)
    by_gen: dict[int, list[dict[str, Any]]] = defaultdict(list)
    by_fam: dict[int, list[dict[str, Any]]] = defaultdict(list)
    by_ord: dict[int, list[dict[str, Any]]] = defaultdict(list)
    by_cls: dict[str, list[dict[str, Any]]] = defaultdict(list)
    by_phy: dict[int, list[dict[str, Any]]] = defaultdict(list)

    for r in records:
        if r["sp_tid"] is not None:
            by_sp[r["sp_tid"]].append(r)
        if r["gen_tid"] is not None:
            by_gen[r["gen_tid"]].append(r)
        if r["fam_tid"] is not None:
            by_fam[r["fam_tid"]].append(r)
        if r["ord_tid"] is not None:
            by_ord[r["ord_tid"]].append(r)
        if r["cls_key"]:
            by_cls[r["cls_key"]].append(r)
        if r["phy_tid"] is not None:
            by_phy[r["phy_tid"]].append(r)

    pool_summary_rows: list[dict[str, Any]] = []
    b1_sp_rows: list[dict[str, Any]] = []
    selected_rows: list[dict[str, Any]] = []
    b1_counts_by_class: dict[str, dict[int, int]] = {}

    for t in targets:
        cls = t["class_name"]
        tb = t["base_accession"]
        sp_t = t["sp_tid"]
        gen_t = t["gen_tid"]
        fam_t = t["fam_tid"]
        ord_t = t["ord_tid"]
        cls_k = t["cls_key"]
        phy_t = t["phy_tid"]
        gt_bp = t["gt_bp"]

        tier_a = [c for c in by_sp.get(sp_t, []) if passes_anti_leakage_and_len(c, t)]

        delta_a = len(tier_a) - t["exp01_clean_pool_size"]
        if abs(delta_a) > 2:
            logger.warning(
                "Tier A count delta > 2 for %s (%s): scout=%d vs exp01=%d (delta=%+d)",
                cls,
                t["species_name"],
                len(tier_a),
                t["exp01_clean_pool_size"],
                delta_a,
            )

        tier_b1: list[dict[str, Any]] = []
        tier_b2: list[dict[str, Any]] = []
        for c in by_gen.get(gen_t, []):
            if c["sp_tid"] == sp_t:
                continue
            if not passes_anti_leakage_and_len(c, t):
                continue
            if is_named(c["sp_tid"]):
                tier_b1.append(c)
            else:
                tier_b2.append(c)

        tier_c = [
            c
            for c in by_fam.get(fam_t, [])
            if c["gen_tid"] is not None
            and c["gen_tid"] != gen_t
            and is_named(c["sp_tid"])
            and passes_anti_leakage_and_len(c, t)
        ]
        tier_d = [
            c
            for c in by_ord.get(ord_t, [])
            if c["fam_tid"] != fam_t
            and c["gen_tid"] is not None
            and c["gen_tid"] != gen_t
            and is_named(c["sp_tid"])
            and passes_anti_leakage_and_len(c, t)
        ]
        tier_e = [
            c
            for c in by_cls.get(cls_k, [])
            if c["ord_tid"] != ord_t
            and c["gen_tid"] is not None
            and c["gen_tid"] != gen_t
            and is_named(c["sp_tid"])
            and passes_anti_leakage_and_len(c, t)
        ]
        tier_f = [
            c
            for c in by_phy.get(phy_t, [])
            if c["cls_key"] != cls_k
            and c["gen_tid"] is not None
            and c["gen_tid"] != gen_t
            and is_named(c["sp_tid"])
            and passes_anti_leakage_and_len(c, t)
        ]

        # Group Tier B1 by species
        b1_by_sp: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for c in tier_b1:
            b1_by_sp[c["sp_tid"]].append(c)
        b1_counts_by_class[cls] = {sp: len(lst) for sp, lst in b1_by_sp.items()}

        for sp_id in sorted(b1_by_sp, key=lambda x: (-len(b1_by_sp[x]), sci_name.get(x, ""))):
            lst = b1_by_sp[sp_id]
            b1_sp_rows.append({
                "class_name": cls,
                "target_species": t["species_name"],
                "species_taxid": sp_id,
                "species_name": sci_name.get(sp_id, ""),
                "n_hq_assemblies": len(lst),
            })

        if t["species_name"] in ("Elizabethkingia anophelis", "Escherichia coli"):
            logger.info("--- Tier B1 per-species counts for %s (%s) ---", t["species_name"], cls)
            for sp_id in sorted(b1_by_sp, key=lambda x: (-len(b1_by_sp[x]), sci_name.get(x, ""))):
                logger.info(
                    "  taxid=%d | %s : %d HQ assemblies",
                    sp_id,
                    sci_name.get(sp_id, ""),
                    len(b1_by_sp[sp_id]),
                )

        pool_summary_rows.append({
            "phylum": t["phylum"],
            "class_name": cls,
            "family_name": t["family_name"],
            "genus_name": t["genus_name"],
            "target_species": t["species_name"],
            "base_accession": tb,
            "exp01_clean_pool_A": t["exp01_clean_pool_size"],
            "tier_A_asm": len(tier_a),
            "tier_A_delta_vs_exp01": delta_a,
            "tier_B1_asm": len(tier_b1),
            "tier_B1_species": len(b1_by_sp),
            "tier_B2_unnamed_asm": len(tier_b2),
            "tier_B2_unnamed_species": len({c["sp_tid"] for c in tier_b2}),
            "tier_C_asm": len(tier_c),
            "tier_C_species": len({c["sp_tid"] for c in tier_c}),
            "tier_C_genera": len({c["gen_tid"] for c in tier_c}),
            "tier_D_asm": len(tier_d),
            "tier_D_species": len({c["sp_tid"] for c in tier_d}),
            "tier_D_genera": len({c["gen_tid"] for c in tier_d}),
            "tier_E_asm": len(tier_e),
            "tier_E_species": len({c["sp_tid"] for c in tier_e}),
            "tier_E_genera": len({c["gen_tid"] for c in tier_e}),
            "tier_F_phylum_asm": len(tier_f),
            "tier_F_phylum_species": len({c["sp_tid"] for c in tier_f}),
            "tier_F_phylum_genera": len({c["gen_tid"] for c in tier_f}),
        })

        def make_sel_row(cand: dict[str, Any], tier_label: str, origin_tag: str) -> dict[str, Any]:
            return {
                "class_name": cls,
                "target_species": t["species_name"],
                "base_accession": tb,
                "gt_accession": t["gt_accession"],
                "gt_fasta": str(t["gt_fasta"]),
                "gt_bp": gt_bp,
                "tier": tier_label,
                "selection_origin": origin_tag,
                "ref_accession": cand["acc"],
                "ref_species_taxid": cand["sp_tid"],
                "ref_species_name": sci_name.get(cand["sp_tid"], ""),
                "ref_genus_taxid": cand["gen_tid"],
                "ref_genus_name": sci_name.get(cand["gen_tid"], ""),
                "ref_bp": cand["ref_bp"],
                "len_ratio": cand["ref_bp"] / gt_bp,
                "contig_count": cand["contigs"],
                "assembly_level": cand["asm_level"],
                "ftp_path": cand["ftp_path"],
            }

        # 1) Tier A scout for B. fragilis only (20 reused exp-01 + 50 additional)
        n_sel_a = 0
        if tb == BFRAG_BASE_ACC:
            bfrag_set = set(bfrag_panel_accs)
            tier_a_by_acc = {c["acc"]: c for c in tier_a}
            reused_a: list[dict[str, Any]] = []
            for acc in sorted(bfrag_panel_accs):
                if acc not in tier_a_by_acc:
                    raise RuntimeError(f"exp-01 B. fragilis panel acc {acc} missing from Tier A pool!")
                reused_a.append(tier_a_by_acc[acc])
                selected_rows.append(make_sel_row(tier_a_by_acc[acc], "A", "exp01_reused"))

            rem_a = [c for c in tier_a if c["acc"] not in bfrag_set]
            rem_a.sort(key=lambda c: c["acc"])
            rng_a = random.Random(RANDOM_SEED)
            rng_a.shuffle(rem_a)
            rem_a.sort(key=lambda c: (0 if c["asm_level"] == "Complete Genome" else 1, c["contigs"]))
            extra_a = rem_a[:BFRAG_EXTRA_TIER_A]
            for c in extra_a:
                selected_rows.append(make_sel_row(c, "A", "scout_new"))
            n_sel_a = len(reused_a) + len(extra_a)

        # 2) Tier B1 scout (1 best per named congeneric species; round-robin up to 20 if <=15 species)
        sorted_sp_ids = sorted(b1_by_sp.keys())
        for sp_id in sorted_sp_ids:
            b1_by_sp[sp_id].sort(key=lambda c: rep_sort_key(c, gt_bp))

        sel_b1: list[dict[str, Any]] = []
        for sp_id in sorted_sp_ids:
            sel_b1.append(b1_by_sp[sp_id][0])

        if len(sorted_sp_ids) <= TIER_B1_LOW_SP_THRESHOLD:
            round_k = 1
            while len(sel_b1) < TIER_B1_EXPAND_CAP:
                round_items = [b1_by_sp[sp][round_k] for sp in sorted_sp_ids if len(b1_by_sp[sp]) > round_k]
                if not round_items:
                    break
                if len(sel_b1) + len(round_items) <= TIER_B1_EXPAND_CAP:
                    sel_b1.extend(round_items)
                else:
                    rng_b = random.Random(RANDOM_SEED + round_k)
                    rng_b.shuffle(round_items)
                    need = TIER_B1_EXPAND_CAP - len(sel_b1)
                    sel_b1.extend(round_items[:need])
                round_k += 1

        for c in sel_b1:
            selected_rows.append(make_sel_row(c, "B1", "scout_b1"))

        # 3) Tier C/D/E cross-genus stress scout (10 distinct genera, C -> D -> E)
        used_genera: set[int] = set()
        sel_cg_counts = {"C": 0, "D": 0, "E": 0}
        sel_cg_total = 0
        for tier_label, pool_list in (("C", tier_c), ("D", tier_d), ("E", tier_e)):
            if sel_cg_total >= CROSS_GENUS_TARGET_N:
                break
            by_g: dict[int, list[dict[str, Any]]] = defaultdict(list)
            for c in pool_list:
                gid = c["gen_tid"]
                if gid in used_genera:
                    continue
                by_g[gid].append(c)
            if not by_g:
                continue
            g_ids = sorted(by_g.keys())
            reps = []
            for gid in g_ids:
                by_g[gid].sort(key=lambda c: rep_sort_key(c, gt_bp))
                reps.append(by_g[gid][0])
            rng_cg = random.Random(f"{RANDOM_SEED}:{tb}:{tier_label}")
            rng_cg.shuffle(reps)
            take = reps[: CROSS_GENUS_TARGET_N - sel_cg_total]
            for c in take:
                used_genera.add(c["gen_tid"])
                selected_rows.append(make_sel_row(c, tier_label, "scout_cross_genus"))
                sel_cg_counts[tier_label] += 1
                sel_cg_total += 1

        logger.info(
            "Pool & scout | %-21s | A=%4d (d=%+d) | B1=%4d/%2dsp | B2=%3d | C=%4d(%2dg) D=%4d(%2dg) E=%4d(%2dg) F=%4d | sel A=%d B1=%d C/D/E=%d/%d/%d",
            cls,
            len(tier_a),
            delta_a,
            len(tier_b1),
            len(b1_by_sp),
            len(tier_b2),
            len(tier_c),
            len({c["gen_tid"] for c in tier_c}),
            len(tier_d),
            len({c["gen_tid"] for c in tier_d}),
            len(tier_e),
            len({c["gen_tid"] for c in tier_e}),
            len(tier_f),
            n_sel_a,
            len(sel_b1),
            sel_cg_counts["C"],
            sel_cg_counts["D"],
            sel_cg_counts["E"],
        )

    return pool_summary_rows, b1_sp_rows, selected_rows, b1_counts_by_class


# ---------------------------------------------------------------------------
# Genome Validation & Parallel Download
# ---------------------------------------------------------------------------
def validate_fasta_gz(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    first_nonempty: str | None = None
    total_bp = 0
    try:
        with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if first_nonempty is None:
                    first_nonempty = s
                    if not s.startswith(">"):
                        return False
                elif not s.startswith(">"):
                    total_bp += len(s)
    except Exception:
        return False
    return first_nonempty is not None and total_bp > MIN_FASTA_BP


def download_via_datasets_fallback(acc: str, dest_gz: Path) -> tuple[bool, str]:
    TMPDIR.mkdir(parents=True, exist_ok=True)
    work_zip = TMPDIR / f"ds_{acc}.zip"
    work_dir = TMPDIR / f"ds_{acc}_bag"
    part_gz = dest_gz.with_suffix(".fna.gz.part")
    try:
        shutil.rmtree(work_dir, ignore_errors=True)
        work_zip.unlink(missing_ok=True)
        cmd = [
            "datasets", "download", "genome", "accession", acc,
            "--include", "genome",
            "--no-progressbar",
            "--filename", str(work_zip),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if res.returncode != 0 or not work_zip.is_file():
            return False, f"datasets failed: {(res.stderr or res.stdout).strip()[:200]}"
        work_dir.mkdir(parents=True, exist_ok=True)
        uz = subprocess.run(["unzip", "-q", "-o", str(work_zip), "-d", str(work_dir)], capture_output=True, text=True)
        if uz.returncode != 0:
            return False, f"unzip failed: {(uz.stderr or uz.stdout).strip()[:200]}"
        acc_dir = work_dir / "ncbi_dataset" / "data" / acc
        fnas = sorted(p for p in acc_dir.glob("*.fna") if p.stat().st_size > 0) if acc_dir.is_dir() else []
        if not fnas:
            return False, "datasets produced no .fna"
        chosen = next((p for p in fnas if "genomic" in p.name), fnas[0])
        with chosen.open("rb") as src, gzip.open(part_gz, "wb", compresslevel=6) as dst:
            shutil.copyfileobj(src, dst)
        if not validate_fasta_gz(part_gz):
            part_gz.unlink(missing_ok=True)
            return False, "datasets output failed FASTA validation"
        os.replace(part_gz, dest_gz)
        return True, "datasets_fallback"
    except Exception as exc:
        part_gz.unlink(missing_ok=True)
        return False, f"datasets exception: {exc}"
    finally:
        work_zip.unlink(missing_ok=True)
        shutil.rmtree(work_dir, ignore_errors=True)


def fetch_one_genome(
    row: dict[str, Any],
    exp01_panel_index: dict[str, Path],
) -> tuple[str, str, str, str]:
    """Return (status, source, local_path_str, error_msg)."""
    acc = row["ref_accession"]
    cls = row["class_name"].replace(" ", "_")
    cls_dir = SCOUT_GENOMES_DIR / cls
    cls_dir.mkdir(parents=True, exist_ok=True)

    # Reuse read-only exp-01 panel FASTA via symlink if available
    if acc in exp01_panel_index:
        src = exp01_panel_index[acc]
        link_path = cls_dir / f"{acc}.fna"
        if link_path.is_symlink() or link_path.exists():
            if link_path.resolve() != src.resolve():
                link_path.unlink()
                link_path.symlink_to(src)
        else:
            link_path.symlink_to(src)
        return "ok", "symlink_exp01", str(link_path), ""

    dest_gz = cls_dir / f"{acc}.fna.gz"
    if dest_gz.is_file() and validate_fasta_gz(dest_gz):
        return "ok", "cached_local", str(dest_gz), ""

    url = ftp_to_https_fna_gz(row["ftp_path"])
    part_gz = cls_dir / f"{acc}.fna.gz.part"
    last_err = ""

    for attempt in range(MAX_RETRIES):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "RefScaff-Bench-exp02-scout/1.0"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp, part_gz.open("wb") as out:
                shutil.copyfileobj(resp, out, length=1024 * 256)
            if validate_fasta_gz(part_gz):
                os.replace(part_gz, dest_gz)
                return "ok", "https_ncbi_ftp", str(dest_gz), ""
            last_err = "downloaded file failed gzip/FASTA validation"
            part_gz.unlink(missing_ok=True)
        except Exception as exc:
            last_err = str(exc)[:200]
            part_gz.unlink(missing_ok=True)
        if attempt < MAX_RETRIES - 1:
            time.sleep(RETRY_BACKOFFS[attempt])

    # Single-accession NCBI datasets fallback
    ok_ds, msg_ds = download_via_datasets_fallback(acc, dest_gz)
    if ok_ds:
        return "ok", msg_ds, str(dest_gz), ""
    return "failed", "failed", "", f"https={last_err}; {msg_ds}"


def download_all_scout_genomes(
    selected_rows: list[dict[str, Any]],
    exp01_panel_index: dict[str, Path],
    logger: logging.Logger,
) -> dict[str, int]:
    t0 = time.time()
    stats = Counter()
    failures: list[tuple[str, str, str]] = []

    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_DL_WORKERS) as ex:
        fut_to_row = {ex.submit(fetch_one_genome, r, exp01_panel_index): r for r in selected_rows}
        done_cnt = 0
        total = len(selected_rows)
        for fut in concurrent.futures.as_completed(fut_to_row):
            r = fut_to_row[fut]
            status, source, local_path, err = fut.result()
            r["download_status"] = status
            r["download_source"] = source
            r["local_path"] = local_path
            r["download_error"] = err
            stats[source] += 1
            if status != "ok":
                failures.append((r["class_name"], r["ref_accession"], err))
            done_cnt += 1
            if done_cnt % 50 == 0 or done_cnt == total:
                logger.info("Download progress: %d/%d complete (elapsed %.1fs)", done_cnt, total, time.time() - t0)

    if failures:
        logger.warning("Failed downloads (%d): %s", len(failures), failures[:20])
    logger.info("Download summary: %s (total %.1fs)", dict(stats), time.time() - t0)
    return dict(stats)


# ---------------------------------------------------------------------------
# Distance Profiling: skani standard, skani --slow, fastANI
# ---------------------------------------------------------------------------
def _match_acc(path_str: str, path_to_acc: dict[str, str], name_to_acc: dict[str, str]) -> str | None:
    p = path_str.strip()
    if p in path_to_acc:
        return path_to_acc[p]
    nm = Path(p).name
    return name_to_acc.get(nm)


def profile_distances(
    selected_rows: list[dict[str, Any]],
    logger: logging.Logger,
) -> None:
    TMPDIR.mkdir(parents=True, exist_ok=True)
    by_class: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in selected_rows:
        if r["download_status"] == "ok":
            by_class[r["class_name"]].append(r)

    t0 = time.time()
    for cls in sorted(by_class):
        rows = by_class[cls]
        gt_fasta = rows[0]["gt_fasta"]
        safe_cls = cls.replace(" ", "_")

        ref_list_path = TMPDIR / f"exp02_refs_{safe_cls}.txt"
        skani_std_out = TMPDIR / f"exp02_skani_std_{safe_cls}.tsv"
        skani_slow_out = TMPDIR / f"exp02_skani_slow_{safe_cls}.tsv"
        fastani_out = TMPDIR / f"exp02_fastani_{safe_cls}.tsv"

        path_to_acc: dict[str, str] = {}
        name_to_acc: dict[str, str] = {}
        ref_paths: list[str] = []
        for r in rows:
            lp = r["local_path"]
            acc = r["ref_accession"]
            path_to_acc[lp] = acc
            name_to_acc[Path(lp).name] = acc
            ref_paths.append(lp)

        ref_list_path.write_text("\n".join(ref_paths) + "\n")

        # 1) Standard skani (exp-01 parity flags: -c 125 -s 80, --min-af 0 to report AF<15% too)
        cmd_std = [
            "skani", "dist",
            "-q", gt_fasta,
            "--rl", str(ref_list_path),
            "--min-af", "0",
            "-t", str(DISTANCE_THREADS),
            "-o", str(skani_std_out),
        ]
        res_std = subprocess.run(cmd_std, capture_output=True, text=True)
        if res_std.returncode != 0:
            raise RuntimeError(f"skani std failed for {cls}: {res_std.stderr[:300]}")
        std_map: dict[str, tuple[float, float, float]] = {}
        if skani_std_out.is_file():
            with skani_std_out.open(newline="") as fh:
                for rec in csv.DictReader(fh, delimiter="\t"):
                    acc = _match_acc(rec["Ref_file"], path_to_acc, name_to_acc)
                    if acc:
                        std_map[acc] = (
                            float(rec["ANI"]),
                            float(rec["Align_fraction_ref"]),
                            float(rec["Align_fraction_query"]),
                        )

        # 2) Most-sensitive skani (--slow -s 50 -m 200 --min-af 0)
        cmd_slow = [
            "skani", "dist",
            "-q", gt_fasta,
            "--rl", str(ref_list_path),
            "--slow", "--min-af", "0", "-s", "50", "-m", "200",
            "-t", str(DISTANCE_THREADS),
            "-o", str(skani_slow_out),
        ]
        res_slow = subprocess.run(cmd_slow, capture_output=True, text=True)
        if res_slow.returncode != 0:
            raise RuntimeError(f"skani slow failed for {cls}: {res_slow.stderr[:300]}")
        slow_map: dict[str, tuple[float, float, float]] = {}
        if skani_slow_out.is_file():
            with skani_slow_out.open(newline="") as fh:
                for rec in csv.DictReader(fh, delimiter="\t"):
                    acc = _match_acc(rec["Ref_file"], path_to_acc, name_to_acc)
                    if acc:
                        slow_map[acc] = (
                            float(rec["ANI"]),
                            float(rec["Align_fraction_ref"]),
                            float(rec["Align_fraction_query"]),
                        )

        # 3) fastANI (--minFraction 0.0) -- NOTE: col 0 = query (GT), col 1 = ref (scout)
        cmd_fa = [
            "fastANI",
            "-q", gt_fasta,
            "--rl", str(ref_list_path),
            "--minFraction", "0.0",
            "-t", str(DISTANCE_THREADS),
            "-o", str(fastani_out),
        ]
        res_fa = subprocess.run(cmd_fa, capture_output=True, text=True)
        if res_fa.returncode != 0:
            raise RuntimeError(f"fastANI failed for {cls}: {res_fa.stderr[:300]}")
        fa_map: dict[str, tuple[float, int, int, float]] = {}
        if fastani_out.is_file():
            with fastani_out.open() as fh:
                for line in fh:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 5:
                        continue
                    acc = _match_acc(parts[1], path_to_acc, name_to_acc)
                    if acc:
                        ani = float(parts[2])
                        mapped = int(parts[3])
                        total_frags = int(parts[4])
                        af_q = (100.0 * mapped / total_frags) if total_frags > 0 else 0.0
                        fa_map[acc] = (ani, mapped, total_frags, af_q)

        for r in rows:
            acc = r["ref_accession"]
            if acc in std_map:
                r["skani_ani"], r["skani_af_ref"], r["skani_af_query"] = std_map[acc]
            else:
                r["skani_ani"] = None
                r["skani_af_ref"] = None
                r["skani_af_query"] = None

            if acc in slow_map:
                r["skani_slow_ani"], r["skani_slow_af_ref"], r["skani_slow_af_query"] = slow_map[acc]
            else:
                r["skani_slow_ani"] = None
                r["skani_slow_af_ref"] = None
                r["skani_slow_af_query"] = None

            if acc in fa_map:
                (
                    r["fastani_ani"],
                    r["fastani_mapped_frags"],
                    r["fastani_total_frags"],
                    r["fastani_af_query"],
                ) = fa_map[acc]
            else:
                r["fastani_ani"] = None
                r["fastani_mapped_frags"] = None
                r["fastani_total_frags"] = None
                r["fastani_af_query"] = None

        # Cleanup temp files in $TMPDIR
        for p in (ref_list_path, skani_std_out, skani_slow_out, fastani_out):
            p.unlink(missing_ok=True)

        logger.info(
            "Profiled %-21s | n=%2d | skani_std=%2d | skani_slow=%2d | fastANI=%2d",
            cls,
            len(rows),
            len(std_map),
            len(slow_map),
            len(fa_map),
        )

    logger.info("Finished distance profiling for all 13 Classes in %.1fs.", time.time() - t0)


# ---------------------------------------------------------------------------
# Summaries & Serialization
# ---------------------------------------------------------------------------
def fmt_opt(val: float | int | None, dec: int = 4) -> str:
    if val is None:
        return "NA"
    if isinstance(val, int):
        return str(val)
    return f"{val:.{dec}f}"


def stats_summary(vals: list[float]) -> dict[str, Any]:
    if not vals:
        return {"n": 0, "min": None, "median": None, "max": None}
    return {
        "n": len(vals),
        "min": round(min(vals), 2),
        "median": round(statistics.median(vals), 2),
        "max": round(max(vals), 2),
    }


def write_outputs_and_summarize(
    targets: list[dict[str, Any]],
    pool_summary_rows: list[dict[str, Any]],
    b1_sp_rows: list[dict[str, Any]],
    selected_rows: list[dict[str, Any]],
    b1_counts_by_class: dict[str, dict[int, int]],
    dl_stats: dict[str, int],
    logger: logging.Logger,
) -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1) candidate_pools_summary.tsv
    pool_tsv = RESULTS_DIR / "candidate_pools_summary.tsv"
    pool_cols = list(pool_summary_rows[0].keys())
    with pool_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pool_cols, delimiter="\t")
        w.writeheader()
        w.writerows(pool_summary_rows)

    # 2) tier_B1_per_species_counts.tsv
    b1_sp_tsv = RESULTS_DIR / "tier_B1_per_species_counts.tsv"
    with b1_sp_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["class_name", "target_species", "species_taxid", "species_name", "n_hq_assemblies"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(b1_sp_rows)

    # 3) scout_ani_table.tsv
    ani_tsv = RESULTS_DIR / "scout_ani_table.tsv"
    ani_cols = [
        "class_name",
        "target_species",
        "tier",
        "selection_origin",
        "ref_accession",
        "ref_species_taxid",
        "ref_species_name",
        "ref_genus_name",
        "ref_bp",
        "len_ratio",
        "contig_count",
        "skani_ani",
        "skani_af_ref",
        "skani_af_query",
        "fastani_ani",
        "fastani_af_query",
        "fastani_mapped_frags",
        "fastani_total_frags",
        "skani_slow_ani",
        "skani_slow_af_ref",
        "skani_slow_af_query",
        "download_source",
    ]
    with ani_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ani_cols, delimiter="\t")
        w.writeheader()
        for r in selected_rows:
            w.writerow({
                "class_name": r["class_name"],
                "target_species": r["target_species"],
                "tier": r["tier"],
                "selection_origin": r["selection_origin"],
                "ref_accession": r["ref_accession"],
                "ref_species_taxid": r["ref_species_taxid"],
                "ref_species_name": r["ref_species_name"],
                "ref_genus_name": r["ref_genus_name"],
                "ref_bp": r["ref_bp"],
                "len_ratio": f"{r['len_ratio']:.6f}",
                "contig_count": r["contig_count"],
                "skani_ani": fmt_opt(r.get("skani_ani"), 2),
                "skani_af_ref": fmt_opt(r.get("skani_af_ref"), 2),
                "skani_af_query": fmt_opt(r.get("skani_af_query"), 2),
                "fastani_ani": fmt_opt(r.get("fastani_ani"), 4),
                "fastani_af_query": fmt_opt(r.get("fastani_af_query"), 2),
                "fastani_mapped_frags": fmt_opt(r.get("fastani_mapped_frags"), 0),
                "fastani_total_frags": fmt_opt(r.get("fastani_total_frags"), 0),
                "skani_slow_ani": fmt_opt(r.get("skani_slow_ani"), 2),
                "skani_slow_af_ref": fmt_opt(r.get("skani_slow_af_ref"), 2),
                "skani_slow_af_query": fmt_opt(r.get("skani_slow_af_query"), 2),
                "download_source": r.get("download_source", "failed"),
            })

    # 4) Aggregate summary JSON & class_landscape_summary.tsv
    pool_by_cls = {r["class_name"]: r for r in pool_summary_rows}
    rows_by_cls: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in selected_rows:
        if r.get("download_status") == "ok":
            rows_by_cls[r["class_name"]].append(r)

    class_summaries: list[dict[str, Any]] = []
    bfrag_summary: dict[str, Any] = {}
    edge_species_details: dict[str, list[dict[str, Any]]] = {}
    clonal_species_by_class: dict[str, list[dict[str, Any]]] = {}

    for t in targets:
        cls = t["class_name"]
        sp_name = t["species_name"]
        pinfo = pool_by_cls[cls]
        c_rows = rows_by_cls[cls]

        # B. fragilis Tier A breakdown
        if t["base_accession"] == BFRAG_BASE_ACC:
            a_rows = [r for r in c_rows if r["tier"] == "A"]
            def _is_div1(r: dict[str, Any]) -> bool:
                ani = r.get("skani_ani") if r.get("skani_ani") is not None else r.get("fastani_ani")
                return ani is not None and ani >= 95.0
            div1_all = [r for r in a_rows if _is_div1(r)]
            div2_all = [r for r in a_rows if not _is_div1(r)]
            reused = [r for r in a_rows if r["selection_origin"] == "exp01_reused"]
            new50 = [r for r in a_rows if r["selection_origin"] == "scout_new"]
            bfrag_summary = {
                "total_scouted": len(a_rows),
                "div1_ge95_total": len(div1_all),
                "div2_lt95_total": len(div2_all),
                "reused_20_div1": sum(1 for r in reused if _is_div1(r)),
                "reused_20_div2": sum(1 for r in reused if not _is_div1(r)),
                "new_50_div1": sum(1 for r in new50 if _is_div1(r)),
                "new_50_div2": sum(1 for r in new50 if not _is_div1(r)),
                "div1_skani_stats": stats_summary([r["skani_ani"] for r in div1_all if r.get("skani_ani") is not None]),
                "div2_skani_stats": stats_summary([r["skani_ani"] for r in div2_all if r.get("skani_ani") is not None]),
                "div1_fastani_stats": stats_summary([r["fastani_ani"] for r in div1_all if r.get("fastani_ani") is not None]),
                "div2_fastani_stats": stats_summary([r["fastani_ani"] for r in div2_all if r.get("fastani_ani") is not None]),
                "undetected_skani_count": sum(1 for r in a_rows if r.get("skani_ani") is None),
            }

        # Tier B1: species-level classification using first (best) representative per species
        b1_rows = [r for r in c_rows if r["tier"] == "B1"]
        b1_by_sp: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for r in b1_rows:
            b1_by_sp[r["ref_species_taxid"]].append(r)

        sp_counts_map = b1_counts_by_class[cls]
        ge95_sp: list[dict[str, Any]] = []
        lt95_sp_90_95 = 0
        lt95_sp_82_90 = 0
        lt95_sp_lt82_or_und = 0
        lt95_asm_90_95 = 0
        lt95_asm_82_90 = 0
        lt95_asm_lt82_or_und = 0
        ge95_asm_total = 0

        lt95_skani_vals: list[float] = []
        lt95_fastani_vals: list[float] = []
        lt95_slow_vals: list[float] = []
        lt95_skani_af15 = 0
        lt95_skani_det = 0

        if sp_name in ("Elizabethkingia anophelis", "Escherichia coli"):
            edge_list: list[dict[str, Any]] = []
            for sp_id in sorted(b1_by_sp, key=lambda x: (-sp_counts_map.get(x, 0), x)):
                s_rows = b1_by_sp[sp_id]
                sk_vals = [r["skani_ani"] for r in s_rows if r.get("skani_ani") is not None]
                fa_vals = [r["fastani_ani"] for r in s_rows if r.get("fastani_ani") is not None]
                sl_vals = [r["skani_slow_ani"] for r in s_rows if r.get("skani_slow_ani") is not None]
                af_vals = [r["skani_af_query"] for r in s_rows if r.get("skani_af_query") is not None]
                edge_list.append({
                    "species_taxid": sp_id,
                    "species_name": s_rows[0]["ref_species_name"],
                    "pool_hq_assemblies": sp_counts_map.get(sp_id, 0),
                    "n_scouted": len(s_rows),
                    "skani_ani": stats_summary(sk_vals),
                    "skani_af_query": stats_summary(af_vals),
                    "skani_slow_ani": stats_summary(sl_vals),
                    "fastani_ani": stats_summary(fa_vals),
                })
            edge_species_details[sp_name] = edge_list

        for sp_id, s_rows in sorted(b1_by_sp.items()):
            # Best rep is the first selected row for that species
            rep = s_rows[0]
            pool_n = sp_counts_map.get(sp_id, 0)
            sk_ani = rep.get("skani_ani")
            fa_ani = rep.get("fastani_ani")
            sl_ani = rep.get("skani_slow_ani")
            sk_af_q = rep.get("skani_af_query")
            sk_af_r = rep.get("skani_af_ref")

            # Use skani_ani primarily; fall back to fastani_ani for <~82% where skani is NA
            primary_ani = sk_ani if sk_ani is not None else fa_ani

            if primary_ani is not None and primary_ani >= 95.0:
                ge95_sp.append({
                    "species_taxid": sp_id,
                    "species_name": rep["ref_species_name"],
                    "pool_hq_assemblies": pool_n,
                    "skani_ani": sk_ani,
                    "skani_af_query": sk_af_q,
                    "fastani_ani": fa_ani,
                })
                ge95_asm_total += pool_n
            else:
                if sk_ani is not None:
                    lt95_skani_det += 1
                    lt95_skani_vals.append(sk_ani)
                    max_af = max(sk_af_q or 0.0, sk_af_r or 0.0)
                    if max_af >= 15.0:
                        lt95_skani_af15 += 1
                if fa_ani is not None:
                    lt95_fastani_vals.append(fa_ani)
                if sl_ani is not None:
                    lt95_slow_vals.append(sl_ani)

                if sk_ani is not None and 90.0 <= sk_ani < 95.0:
                    lt95_sp_90_95 += 1
                    lt95_asm_90_95 += pool_n
                elif sk_ani is not None and 82.0 <= sk_ani < 90.0:
                    lt95_sp_82_90 += 1
                    lt95_asm_82_90 += pool_n
                else:
                    lt95_sp_lt82_or_und += 1
                    lt95_asm_lt82_or_und += pool_n

        if ge95_sp:
            clonal_species_by_class[sp_name] = sorted(ge95_sp, key=lambda d: (-d["pool_hq_assemblies"], d["species_name"]))

        # Cross-genus (C/D/E) summary
        cg_rows = [r for r in c_rows if r["tier"] in ("C", "D", "E")]
        cg_tier_counts = Counter(r["tier"] for r in cg_rows)
        cg_skani_vals = [r["skani_ani"] for r in cg_rows if r.get("skani_ani") is not None]
        cg_skani_af1 = [
            r["skani_ani"]
            for r in cg_rows
            if r.get("skani_ani") is not None
            and max(r.get("skani_af_query") or 0.0, r.get("skani_af_ref") or 0.0) >= 1.0
        ]
        cg_skani_af15 = [
            r["skani_ani"]
            for r in cg_rows
            if r.get("skani_ani") is not None
            and max(r.get("skani_af_query") or 0.0, r.get("skani_af_ref") or 0.0) >= 15.0
        ]
        cg_slow_vals = [r["skani_slow_ani"] for r in cg_rows if r.get("skani_slow_ani") is not None]
        cg_slow_af1 = [
            r["skani_slow_ani"]
            for r in cg_rows
            if r.get("skani_slow_ani") is not None
            and max(r.get("skani_slow_af_query") or 0.0, r.get("skani_slow_af_ref") or 0.0) >= 1.0
        ]
        cg_fa_vals = [r["fastani_ani"] for r in cg_rows if r.get("fastani_ani") is not None]

        # Which taxonomic tier alone supplies >=5 distinct genera (or >=5 assemblies)
        first_tier_ge5_gen = "none"
        for label, col_g in (("C", "tier_C_genera"), ("D", "tier_D_genera"), ("E", "tier_E_genera")):
            if pinfo[col_g] >= 5:
                first_tier_ge5_gen = label
                break
        first_tier_ge5_asm = "none"
        for label, col_a in (("C", "tier_C_asm"), ("D", "tier_D_asm"), ("E", "tier_E_asm")):
            if pinfo[col_a] >= 5:
                first_tier_ge5_asm = label
                break

        lt95_sp_total = lt95_sp_90_95 + lt95_sp_82_90 + lt95_sp_lt82_or_und
        lt95_asm_total = lt95_asm_90_95 + lt95_asm_82_90 + lt95_asm_lt82_or_und

        class_summaries.append({
            "class_name": cls,
            "target_species": sp_name,
            "b1_pool_asm": pinfo["tier_B1_asm"],
            "b1_pool_sp": pinfo["tier_B1_species"],
            "b1_scouted_sp": len(b1_by_sp),
            "b1_ge95_sp": len(ge95_sp),
            "b1_ge95_asm": ge95_asm_total,
            "b1_lt95_sp": lt95_sp_total,
            "b1_lt95_asm": lt95_asm_total,
            "b1_90_95_sp": lt95_sp_90_95,
            "b1_90_95_asm": lt95_asm_90_95,
            "b1_82_90_sp": lt95_sp_82_90,
            "b1_82_90_asm": lt95_asm_82_90,
            "b1_lt82_und_sp": lt95_sp_lt82_or_und,
            "b1_lt82_und_asm": lt95_asm_lt82_or_und,
            "b1_lt95_skani_det": lt95_skani_det,
            "b1_lt95_skani_af15": lt95_skani_af15,
            "b1_lt95_skani": stats_summary(lt95_skani_vals),
            "b1_lt95_slow": stats_summary(lt95_slow_vals),
            "b1_lt95_fastani": stats_summary(lt95_fastani_vals),
            "cg_n_scouted": len(cg_rows),
            "cg_sel_C": cg_tier_counts["C"],
            "cg_sel_D": cg_tier_counts["D"],
            "cg_sel_E": cg_tier_counts["E"],
            "cg_skani_det": len(cg_skani_vals),
            "cg_skani_af1_det": len(cg_skani_af1),
            "cg_skani_af15_det": len(cg_skani_af15),
            "cg_skani": stats_summary(cg_skani_vals),
            "cg_slow_det": len(cg_slow_vals),
            "cg_slow_af1_det": len(cg_slow_af1),
            "cg_slow": stats_summary(cg_slow_vals),
            "cg_fastani_det": len(cg_fa_vals),
            "cg_fastani": stats_summary(cg_fa_vals),
            "tier_C_asm": pinfo["tier_C_asm"],
            "tier_C_genera": pinfo["tier_C_genera"],
            "tier_D_asm": pinfo["tier_D_asm"],
            "tier_D_genera": pinfo["tier_D_genera"],
            "tier_E_asm": pinfo["tier_E_asm"],
            "tier_E_genera": pinfo["tier_E_genera"],
            "tier_F_phylum_asm": pinfo["tier_F_phylum_asm"],
            "first_tier_ge5_genera": first_tier_ge5_gen,
            "first_tier_ge5_asm": first_tier_ge5_asm,
        })

    # Write flat TSV summary too
    cls_tsv = RESULTS_DIR / "class_landscape_summary.tsv"
    flat_cols = [
        "class_name", "target_species",
        "b1_pool_asm", "b1_pool_sp", "b1_ge95_sp", "b1_ge95_asm",
        "b1_lt95_sp", "b1_lt95_asm",
        "b1_90_95_sp", "b1_90_95_asm",
        "b1_82_90_sp", "b1_82_90_asm",
        "b1_lt82_und_sp", "b1_lt82_und_asm",
        "b1_lt95_skani_min", "b1_lt95_skani_med", "b1_lt95_skani_max",
        "b1_lt95_fa_min", "b1_lt95_fa_med", "b1_lt95_fa_max",
        "cg_n_scouted", "cg_sel_C", "cg_sel_D", "cg_sel_E",
        "cg_skani_det", "cg_skani_af1_det", "cg_skani_af15_det",
        "cg_skani_med", "cg_slow_det", "cg_slow_af1_det", "cg_fastani_det", "cg_fastani_med",
        "first_tier_ge5_genera", "first_tier_ge5_asm",
    ]
    with cls_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=flat_cols, delimiter="\t")
        w.writeheader()
        for cs in class_summaries:
            w.writerow({
                "class_name": cs["class_name"],
                "target_species": cs["target_species"],
                "b1_pool_asm": cs["b1_pool_asm"],
                "b1_pool_sp": cs["b1_pool_sp"],
                "b1_ge95_sp": cs["b1_ge95_sp"],
                "b1_ge95_asm": cs["b1_ge95_asm"],
                "b1_lt95_sp": cs["b1_lt95_sp"],
                "b1_lt95_asm": cs["b1_lt95_asm"],
                "b1_90_95_sp": cs["b1_90_95_sp"],
                "b1_90_95_asm": cs["b1_90_95_asm"],
                "b1_82_90_sp": cs["b1_82_90_sp"],
                "b1_82_90_asm": cs["b1_82_90_asm"],
                "b1_lt82_und_sp": cs["b1_lt82_und_sp"],
                "b1_lt82_und_asm": cs["b1_lt82_und_asm"],
                "b1_lt95_skani_min": cs["b1_lt95_skani"]["min"],
                "b1_lt95_skani_med": cs["b1_lt95_skani"]["median"],
                "b1_lt95_skani_max": cs["b1_lt95_skani"]["max"],
                "b1_lt95_fa_min": cs["b1_lt95_fastani"]["min"],
                "b1_lt95_fa_med": cs["b1_lt95_fastani"]["median"],
                "b1_lt95_fa_max": cs["b1_lt95_fastani"]["max"],
                "cg_n_scouted": cs["cg_n_scouted"],
                "cg_sel_C": cs["cg_sel_C"],
                "cg_sel_D": cs["cg_sel_D"],
                "cg_sel_E": cs["cg_sel_E"],
                "cg_skani_det": cs["cg_skani_det"],
                "cg_skani_af1_det": cs["cg_skani_af1_det"],
                "cg_skani_af15_det": cs["cg_skani_af15_det"],
                "cg_skani_med": cs["cg_skani"]["median"],
                "cg_slow_det": cs["cg_slow_det"],
                "cg_slow_af1_det": cs["cg_slow_af1_det"],
                "cg_fastani_det": cs["cg_fastani_det"],
                "cg_fastani_med": cs["cg_fastani"]["median"],
                "first_tier_ge5_genera": cs["first_tier_ge5_genera"],
                "first_tier_ge5_asm": cs["first_tier_ge5_asm"],
            })

    report = {
        "random_seed": RANDOM_SEED,
        "download_stats": dl_stats,
        "total_selected": len(selected_rows),
        "total_ok": sum(1 for r in selected_rows if r.get("download_status") == "ok"),
        "total_failed": sum(1 for r in selected_rows if r.get("download_status") != "ok"),
        "failed_items": [
            {"class_name": r["class_name"], "ref_accession": r["ref_accession"], "error": r["download_error"]}
            for r in selected_rows
            if r.get("download_status") != "ok"
        ],
        "b_fragilis_tier_A": bfrag_summary,
        "edge_species_details": edge_species_details,
        "clonal_species_ge95_by_class": clonal_species_by_class,
        "class_summaries": class_summaries,
    }
    report_json = RESULTS_DIR / "scout_summary_report.json"
    report_json.write_text(json.dumps(report, indent=2) + "\n")

    logger.info("Wrote %s", pool_tsv)
    logger.info("Wrote %s", b1_sp_tsv)
    logger.info("Wrote %s", ani_tsv)
    logger.info("Wrote %s", cls_tsv)
    logger.info("Wrote %s", report_json)


def main() -> int:
    logger = setup_logger()
    logger.info("Starting exp-02 empirical ANI landscape scout (seed=%d)", RANDOM_SEED)
    targets = load_targets(logger)
    exp01_panel_index, bfrag_panel_accs = index_exp01_panels(logger)
    tax = load_taxonomy(logger)
    records, _cand_by_acc = stream_hq_bacteria(targets, tax, logger)
    pool_summary_rows, b1_sp_rows, selected_rows, b1_counts_by_class = audit_and_select(
        targets, records, tax, bfrag_panel_accs, logger
    )
    logger.info("Total scout genomes selected: %d", len(selected_rows))
    dl_stats = download_all_scout_genomes(selected_rows, exp01_panel_index, logger)
    profile_distances(selected_rows, logger)
    write_outputs_and_summarize(
        targets, pool_summary_rows, b1_sp_rows, selected_rows, b1_counts_by_class, dl_stats, logger
    )
    logger.info("scout completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
