#!/usr/bin/env python3
"""Locked 2-tier panel construction & distance verification for exp-02.

Constructs 26 paired reference panels (13 x SAME_SP, 13 x DIFF_SP, k = 5 each,
130 real uncompressed .fna files total) using deterministic species-balanced
selection (seed = 42), enforces 4-key anti-leakage hold-out and the 95% ANI
species-boundary gate (with automatic synonym guard), verifies all 130 staged
genomes against both Ground Truth and Draft targets using skani, skani --slow,
and fastANI, and emits clean relative-path manifests and provenance metadata.

Python 3.11 compatible (no backslashes inside f-strings).
"""

from __future__ import annotations

import concurrent.futures
import csv
import datetime as dt
import gzip
import hashlib
import json
import logging
import os
import random
import re
import shutil
import socket
import statistics
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

# ---------------------------------------------------------------------------
# Constants & Dynamic Relative Paths (zero host-specific paths)
# ---------------------------------------------------------------------------
EXP02_DIR = Path(__file__).resolve().parents[2]
EXP01_DIR = EXP02_DIR.parent / "exp-01-reference-count"

VERIFIED_TARGETS_TSV = EXP02_DIR / "data" / "targets" / "verified_13_targets.tsv"
DRAFT_DIR = EXP02_DIR / "data" / "targets" / "draft"
GT_DIR = EXP02_DIR / "data" / "targets" / "ground_truth"

EXP01_META_SUMMARY_TSV = (
    EXP01_DIR / "results" / "02_reference_selection" / "metadata_screening_summary.tsv"
)
EXP01_PANEL_MANIFEST_TSV = (
    EXP01_DIR / "results" / "02_reference_selection" / "reference_panel_manifest.tsv"
)
EXP01_PANELS_DIR = EXP01_DIR / "data" / "references" / "panels"

SCOUT_ANI_TSV = EXP02_DIR / "results" / "01_scout" / "scout_ani_table.tsv"
SCOUT_GENOMES_DIR = EXP02_DIR / "data" / "raw" / "scout_genomes"
ASSEMBLY_SUMMARY_TXT = EXP02_DIR / "data" / "raw" / "ncbi" / "assembly_summary_genbank.txt"
TAXONOMY_DIR = EXP02_DIR / "data" / "raw" / "ncbi" / "taxonomy"

PANELS_DIR = EXP02_DIR / "data" / "references" / "panels"
OUT_DIR = EXP02_DIR / "results" / "02_panel_construction"
TMPDIR = Path(tempfile.gettempdir())

RANDOM_SEED = 42
PANEL_K = 5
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

CLONAL_CONTROL_CLASS = "Alphaproteobacteria"
BFRAG_CLASS = "Bacteroidia"

EXCL_REFSEQ_RE = re.compile(r"metagenome|contaminated", re.IGNORECASE)
NAMED_EXCLUDE_RE = re.compile(
    r"(^|\s)sp\.|\bspp\.|^uncultured|unclassified|metagenome|\bbacterium\b|\bcf\.|\baff\.",
    re.IGNORECASE,
)

def get_forbidden_host_tokens() -> tuple[str, ...]:
    tokens = {
        "/" + "scratch",
        EXP02_DIR.parent.name,
        socket.gethostname().split(".")[0],
    }
    user = os.environ.get("USER", "").strip()
    if user:
        tokens.add(user)
    return tuple(sorted(t for t in tokens if len(t) >= 4))


def setup_logger() -> logging.Logger:
    logger = logging.getLogger("build_exp02_panels")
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


def parse_opt_float(raw: str | None) -> float | None:
    s = (raw or "").strip()
    if not s or s.upper() == "NA":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def fmt_opt(val: float | int | None, dec: int = 4) -> str:
    if val is None:
        return "NA"
    if isinstance(val, int):
        return str(val)
    return f"{val:.{dec}f}"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_uncompressed_fasta(path: Path, min_bp: int = MIN_FASTA_BP) -> tuple[bool, int, str]:
    if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
        return False, 0, "missing_symlink_or_empty"
    first_nonempty: str | None = None
    total_bp = 0
    valid_dna_chars = set("ACGTNacgtnRYKMSWBDHVrykmswbdhv")
    checked_sample = False
    try:
        with path.open("r", encoding="ascii", errors="strict") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if first_nonempty is None:
                    first_nonempty = s
                    if not s.startswith(">"):
                        return False, 0, "missing_fasta_header"
                elif not s.startswith(">"):
                    if not checked_sample:
                        if not set(s).issubset(valid_dna_chars):
                            return False, 0, "non_dna_characters"
                        checked_sample = True
                    total_bp += len(s)
    except Exception as exc:
        return False, 0, f"read_error:{exc}"
    if first_nonempty is None or total_bp < min_bp:
        return False, total_bp, f"too_short:{total_bp}"
    return True, total_bp, "ok"


def validate_fasta_gz(path: Path, min_bp: int = MIN_FASTA_BP) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    first_nonempty: str | None = None
    total_bp = 0
    try:
        with gzip.open(path, "rt", encoding="ascii", errors="strict") as fh:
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
    return first_nonempty is not None and total_bp >= min_bp


def decompress_gz_to_fna(src_gz: Path, dst_fna: Path) -> None:
    part = dst_fna.with_name(dst_fna.name + ".part")
    try:
        with gzip.open(src_gz, "rb") as fin, part.open("wb") as fout:
            shutil.copyfileobj(fin, fout, length=1 << 20)
        ok, _, reason = validate_uncompressed_fasta(part)
        if not ok:
            raise RuntimeError(f"Decompressed FASTA failed validation ({src_gz.name}): {reason}")
        os.replace(part, dst_fna)
    finally:
        part.unlink(missing_ok=True)


def ftp_to_https_fna_gz(ftp_path: str) -> str:
    url = ftp_path.strip().rstrip("/")
    if url.startswith("ftp://"):
        url = "https://" + url[6:]
    asm_dir = url.rsplit("/", 1)[-1]
    return f"{url}/{asm_dir}_genomic.fna.gz"


def download_via_datasets_fallback(acc: str, dest_fna: Path) -> tuple[bool, str]:
    TMPDIR.mkdir(parents=True, exist_ok=True)
    work_zip = TMPDIR / f"exp02_ds_{acc}.zip"
    work_dir = TMPDIR / f"exp02_ds_{acc}_bag"
    part = dest_fna.with_name(dest_fna.name + ".part")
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
        uz = subprocess.run(
            ["unzip", "-q", "-o", str(work_zip), "-d", str(work_dir)],
            capture_output=True,
            text=True,
        )
        if uz.returncode != 0:
            return False, f"unzip failed: {(uz.stderr or uz.stdout).strip()[:200]}"
        acc_dir = work_dir / "ncbi_dataset" / "data" / acc
        fnas = sorted(p for p in acc_dir.glob("*.fna") if p.stat().st_size > 0) if acc_dir.is_dir() else []
        if not fnas:
            return False, "datasets produced no .fna"
        chosen = next((p for p in fnas if "genomic" in p.name), fnas[0])
        shutil.copyfile(chosen, part)
        ok, _, reason = validate_uncompressed_fasta(part)
        if not ok:
            part.unlink(missing_ok=True)
            return False, f"datasets output invalid: {reason}"
        os.replace(part, dest_fna)
        return True, "datasets_fallback"
    except Exception as exc:
        part.unlink(missing_ok=True)
        return False, f"datasets exception: {exc}"
    finally:
        work_zip.unlink(missing_ok=True)
        shutil.rmtree(work_dir, ignore_errors=True)


def stage_diff_or_scout_fna(acc: str, cls_name: str, ftp_path: str, dest_fna: Path) -> str:
    """Stage uncompressed .fna from local scout cache or HTTPS NCBI FTP."""
    scout_cls_dir = SCOUT_GENOMES_DIR / cls_name.replace(" ", "_")
    cached_gz = scout_cls_dir / f"{acc}.fna.gz"
    if cached_gz.is_file() and validate_fasta_gz(cached_gz):
        decompress_gz_to_fna(cached_gz, dest_fna)
        return "scout_cache_decompressed"

    TMPDIR.mkdir(parents=True, exist_ok=True)
    tmp_gz = TMPDIR / f"exp02_dl_{acc}.fna.gz.part"
    url = ftp_to_https_fna_gz(ftp_path)
    last_err = ""
    for attempt in range(MAX_RETRIES):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "RefScaff-Bench-exp02-panel-builder/1.0"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp, tmp_gz.open("wb") as out:
                shutil.copyfileobj(resp, out, length=1 << 18)
            if validate_fasta_gz(tmp_gz):
                decompress_gz_to_fna(tmp_gz, dest_fna)
                tmp_gz.unlink(missing_ok=True)
                return "https_ncbi_ftp"
            last_err = "downloaded gzip failed FASTA validation"
            tmp_gz.unlink(missing_ok=True)
        except Exception as exc:
            last_err = str(exc)[:200]
            tmp_gz.unlink(missing_ok=True)
        if attempt < MAX_RETRIES - 1:
            time.sleep(RETRY_BACKOFFS[attempt])

    ok_ds, msg_ds = download_via_datasets_fallback(acc, dest_fna)
    if ok_ds:
        return msg_ds
    raise RuntimeError(f"Failed to download {acc} ({cls_name}): https={last_err}; {msg_ds}")


# ---------------------------------------------------------------------------
# Targets, exp-01 REF_05 Manifest, and Taxonomy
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
    # Preserve exact verified_13_targets.tsv order (class_idx = 0..12)
    for class_idx, vr in enumerate(verified_rows):
        tb = vr["base_accession"].strip()
        if tb not in meta_by_base:
            raise ValueError(f"Target {tb} missing from exp-01 metadata_screening_summary.tsv")
        mr = meta_by_base[tb]
        gt_acc = vr["gt_accession"].strip()
        draft_acc = vr["draft_accession"].strip()
        if gt_acc != mr["gt_accession"].strip():
            raise ValueError(f"GT accession mismatch for {tb}")
        if draft_acc != mr["draft_accession"].strip():
            raise ValueError(f"Draft accession mismatch for {tb}")

        gt_fasta = GT_DIR / f"{gt_acc}.fna"
        draft_fasta = DRAFT_DIR / f"{draft_acc}.fna"
        for label, fpath, exp_sha in [
            ("GT", gt_fasta, vr["gt_sha256"].strip().lower()),
            ("Draft", draft_fasta, vr["draft_sha256"].strip().lower()),
        ]:
            ok, _, reason = validate_uncompressed_fasta(fpath)
            if not ok:
                raise RuntimeError(f"Invalid {label} FASTA for {tb} ({fpath.name}): {reason}")
            got_sha = sha256_file(fpath)
            if got_sha != exp_sha:
                raise RuntimeError(f"{label} SHA-256 mismatch for {tb}: {got_sha} vs {exp_sha}")

        gt_bp = int(norm_meta(vr.get("fasta_gt_bp")) or norm_meta(vr.get("gt_bp")))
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

        targets.append({
            "class_idx": class_idx,
            "phylum": vr["phylum"].strip(),
            "class_name": vr["class_name"].strip(),
            "family_name": vr["family"].strip(),
            "genus_name": vr["genus"].strip(),
            "species_name": vr["species_name"].strip(),
            "species_taxid": int(mr["species_taxid"].strip()),
            "base_accession": tb,
            "draft_accession": draft_acc,
            "gt_accession": gt_acc,
            "draft_fasta": draft_fasta,
            "gt_fasta": gt_fasta,
            "draft_sha256": vr["draft_sha256"].strip().lower(),
            "gt_sha256": vr["gt_sha256"].strip().lower(),
            "gt_bp": gt_bp,
            "draft_bioproject": draft_bp_proj,
            "gt_bioproject": gt_bp_proj,
            "bioprojects": {x for x in (draft_bp_proj, gt_bp_proj) if x},
            "draft_biosample": draft_bs,
            "gt_biosample": gt_bs,
            "biosamples": {x for x in (draft_bs, gt_bs) if x},
            "gt_paired_asm": gt_paired,
            "paired_bases": paired_bases,
            "cohort_flag": (
                "clonal_genus_control"
                if vr["class_name"].strip() == CLONAL_CONTROL_CLASS
                else "true_cross_species"
            ),
        })

    logger.info("Loaded and SHA-256 verified all %d target pairs (26/26 FASTAs).", len(targets))
    return targets


def load_exp01_manifest() -> dict[str, list[dict[str, str]]]:
    by_class: dict[str, list[dict[str, str]]] = defaultdict(list)
    with EXP01_PANEL_MANIFEST_TSV.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            by_class[row["class_name"].strip()].append(row)
    for cls in by_class:
        by_class[cls].sort(key=lambda r: int(r["panel_rank"]))
    return dict(by_class)


def load_scout_info(logger: logging.Logger) -> tuple[dict[str, set[int]], list[dict[str, Any]]]:
    """Return (synonym_sp_taxids_by_class, bfrag_div1_tier_a_rows)."""
    synonyms: dict[str, set[int]] = defaultdict(set)
    bfrag_div1: list[dict[str, Any]] = []

    with SCOUT_ANI_TSV.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cls = r["class_name"].strip()
            tier = r["tier"].strip()
            s_ani = parse_opt_float(r.get("skani_ani"))
            f_ani = parse_opt_float(r.get("fastani_ani"))
            if tier == "B1" and cls != CLONAL_CONTROL_CLASS:
                if (s_ani is not None and s_ani >= 95.0) or (f_ani is not None and f_ani >= 95.0):
                    synonyms[cls].add(int(r["ref_species_taxid"]))
            if tier == "A" and cls == BFRAG_CLASS:
                if s_ani is not None and s_ani >= 95.0:
                    bfrag_div1.append({
                        "ref_accession": r["ref_accession"].strip(),
                        "selection_origin": r["selection_origin"].strip(),
                        "skani_ani": s_ani,
                        "fastani_ani": f_ani,
                        "contig_count": int(r["contig_count"]),
                        "len_ratio": float(r["len_ratio"]),
                    })

    total_syn = sum(len(v) for v in synonyms.values())
    logger.info(
        "Loaded %d >=95%% ANI synonym species across %d non-clonal Classes; %d B. fragilis Div I Tier A hits.",
        total_syn,
        len(synonyms),
        len(bfrag_div1),
    )
    return dict(synonyms), bfrag_div1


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
        "Loaded taxdump in %.1fs (%d nodes, %d merged, %d names).",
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
        "sci_name": sci_name,
        "resolve_lineage": resolve_lineage,
        "is_named_species": is_named_species,
    }


def stream_assembly_summary(
    targets: list[dict[str, Any]],
    tax: dict[str, Any],
    extra_accs: set[str],
    logger: logging.Logger,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    resolve_lineage = tax["resolve_lineage"]
    sci_name = tax["sci_name"]
    gt_acc_to_target = {t["gt_accession"]: t for t in targets}
    gt_verified: set[str] = set()

    t0 = time.time()
    n_total = 0
    hq_records: list[dict[str, Any]] = []
    any_by_acc: dict[str, dict[str, Any]] = {}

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
        min_cols = max(
            i_acc, i_bp, i_bs, i_tid, i_stid, i_ver, i_lvl, i_paired, i_ftp, i_excl, i_gsz, i_ctg
        ) + 1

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
                sp_l, gen_l, fam_l, ord_l, cls_k, cls_n, phy_l, dom_l = resolve_lineage(
                    parse_pos_int(parts[i_tid]), obs_sp
                )
                t["sp_tid"] = sp_l
                t["gen_tid"] = gen_l
                t["fam_tid"] = fam_l
                t["ord_tid"] = ord_l
                t["cls_key"] = cls_k
                t["phy_tid"] = phy_l
                t["dom_tid"] = dom_l

            is_extra = acc in extra_accs
            ver_ok = parts[i_ver] == "latest"
            asm_lvl = parts[i_lvl]
            lvl_ok = asm_lvl in GOOD_LEVELS
            ctg = parse_pos_int(parts[i_ctg])
            ctg_ok = MIN_CONTIGS <= ctg <= MAX_CONTIGS
            excl = norm_meta(parts[i_excl])
            excl_ok = not (excl and EXCL_REFSEQ_RE.search(excl))
            ref_bp = parse_pos_int(parts[i_gsz])
            bp_ok = ref_bp > 0
            ftp_path = norm_meta(parts[i_ftp])
            ftp_ok = bool(ftp_path)

            if not is_extra and not (ver_ok and lvl_ok and ctg_ok and excl_ok and bp_ok and ftp_ok):
                continue

            raw_tid = parse_pos_int(parts[i_tid])
            raw_stid = parse_pos_int(parts[i_stid])
            sp_tid, gen_tid, fam_tid, ord_tid, cls_key, cls_name, phy_tid, dom_tid = resolve_lineage(
                raw_tid, raw_stid
            )
            dom_name = sci_name.get(dom_tid, "") if dom_tid is not None else ""
            dom_ok = dom_tid == 2 or dom_name == "Bacteria"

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
                "sp_name": sci_name.get(sp_tid, "") if sp_tid is not None else "",
                "gen_name": sci_name.get(gen_tid, "") if gen_tid is not None else "",
                "org_name": parts[i_org].strip(),
            }
            if is_extra:
                any_by_acc[acc] = rec
            if ver_ok and lvl_ok and ctg_ok and excl_ok and bp_ok and ftp_ok and dom_ok:
                hq_records.append(rec)
                any_by_acc[acc] = rec

    if len(gt_verified) != len(targets):
        missing = sorted(set(t["base_accession"] for t in targets) - gt_verified)
        raise RuntimeError(f"Missing GT accessions in assembly summary: {missing}")

    logger.info(
        "Streamed %d rows in %.1fs -> %d HQ bacterial assemblies (indexed %d extra lookup accs).",
        n_total,
        time.time() - t0,
        len(hq_records),
        len(extra_accs),
    )
    return hq_records, any_by_acc


# ---------------------------------------------------------------------------
# Anti-Leakage Check & Sorting
# ---------------------------------------------------------------------------
def check_anti_leakage(rec: dict[str, Any], target: dict[str, Any]) -> dict[str, bool]:
    tb = target["base_accession"]
    paired_bases = target["paired_bases"]
    cb = rec["base_acc"]
    cp = rec["paired_base"]
    cbp = rec["bioproject"]
    cbs = rec["biosample"]
    return {
        "base_acc_leak": cb == tb,
        "mirror_leak": (cb in paired_bases) or bool(cp and (cp == tb or cp in paired_bases)),
        "bioproject_leak": bool(cbp and cbp in target["bioprojects"]),
        "biosample_leak": bool(cbs and cbs in target["biosamples"]),
    }


def passes_anti_leakage(rec: dict[str, Any], target: dict[str, Any]) -> bool:
    chk = check_anti_leakage(rec, target)
    return not any(chk.values())


def passes_len_ratio(rec: dict[str, Any], target: dict[str, Any]) -> bool:
    ratio = rec["ref_bp"] / target["gt_bp"]
    return LEN_RATIO_MIN <= ratio <= LEN_RATIO_MAX


def candidate_sort_key(rec: dict[str, Any], gt_bp: int) -> tuple[int, int, float, str]:
    ratio = rec["ref_bp"] / gt_bp
    return (
        0 if rec["asm_level"] == "Complete Genome" else 1,
        rec["contigs"],
        abs(ratio - 1.0),
        rec["acc"],
    )


# ---------------------------------------------------------------------------
# Distance Profiling
# ---------------------------------------------------------------------------
def _match_acc(path_str: str, path_to_acc: dict[str, str], name_to_acc: dict[str, str]) -> str | None:
    p = path_str.strip()
    if p in path_to_acc:
        return path_to_acc[p]
    return name_to_acc.get(Path(p).name)


def run_distance_suite(
    query_fasta: Path,
    entries: list[dict[str, Any]],
    tag: str,
) -> dict[str, dict[str, Any]]:
    TMPDIR.mkdir(parents=True, exist_ok=True)
    ref_list = TMPDIR / f"exp02_pb_refs_{tag}.txt"
    skani_std_out = TMPDIR / f"exp02_pb_skani_std_{tag}.tsv"
    skani_slow_out = TMPDIR / f"exp02_pb_skani_slow_{tag}.tsv"
    fastani_out = TMPDIR / f"exp02_pb_fastani_{tag}.tsv"

    path_to_acc: dict[str, str] = {}
    name_to_acc: dict[str, str] = {}
    lines: list[str] = []
    for e in entries:
        fp = str(e["abs_fasta_path"])
        acc = e["ref_accession"]
        path_to_acc[fp] = acc
        name_to_acc[Path(fp).name] = acc
        lines.append(fp)
    ref_list.write_text("\n".join(lines) + "\n")

    try:
        # 1) skani standard (--min-af 0)
        r1 = subprocess.run(
            [
                "skani", "dist",
                "-q", str(query_fasta),
                "--rl", str(ref_list),
                "--min-af", "0",
                "-t", str(DISTANCE_THREADS),
                "-o", str(skani_std_out),
            ],
            capture_output=True,
            text=True,
        )
        if r1.returncode != 0:
            raise RuntimeError(f"skani dist failed ({tag}): {r1.stderr[:300]}")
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

        # 2) skani --slow -s 50 -m 200 --min-af 0
        r2 = subprocess.run(
            [
                "skani", "dist",
                "-q", str(query_fasta),
                "--rl", str(ref_list),
                "--slow", "-s", "50", "-m", "200", "--min-af", "0",
                "-t", str(DISTANCE_THREADS),
                "-o", str(skani_slow_out),
            ],
            capture_output=True,
            text=True,
        )
        if r2.returncode != 0:
            raise RuntimeError(f"skani --slow failed ({tag}): {r2.stderr[:300]}")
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

        # 3) fastANI --minFraction 0.0
        r3 = subprocess.run(
            [
                "fastANI",
                "-q", str(query_fasta),
                "--rl", str(ref_list),
                "--minFraction", "0.0",
                "-t", str(DISTANCE_THREADS),
                "-o", str(fastani_out),
            ],
            capture_output=True,
            text=True,
        )
        if r3.returncode != 0:
            raise RuntimeError(f"fastANI failed ({tag}): {r3.stderr[:300]}")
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

        out: dict[str, dict[str, Any]] = {}
        for e in entries:
            acc = e["ref_accession"]
            s_std = std_map.get(acc)
            s_slow = slow_map.get(acc)
            fa = fa_map.get(acc)
            out[acc] = {
                "skani_ani": s_std[0] if s_std else None,
                "skani_af_ref": s_std[1] if s_std else None,
                "skani_af_query": s_std[2] if s_std else None,
                "skani_slow_ani": s_slow[0] if s_slow else None,
                "skani_slow_af_ref": s_slow[1] if s_slow else None,
                "skani_slow_af_query": s_slow[2] if s_slow else None,
                "fastani_ani": fa[0] if fa else None,
                "fastani_mapped_frags": fa[1] if fa else None,
                "fastani_total_frags": fa[2] if fa else None,
                "fastani_af": fa[3] if fa else None,
            }
        return out
    finally:
        for p in (ref_list, skani_std_out, skani_slow_out, fastani_out):
            p.unlink(missing_ok=True)


# ---------------------------------------------------------------------------
# Panel Construction
# ---------------------------------------------------------------------------
def clean_panel_dir(panel_dir: Path) -> None:
    panel_dir.mkdir(parents=True, exist_ok=True)
    for existing in list(panel_dir.iterdir()):
        if existing.is_symlink() or existing.is_file():
            existing.unlink()
        elif existing.is_dir():
            shutil.rmtree(existing)


def build_same_sp_panel(
    target: dict[str, Any],
    exp01_manifest: dict[str, list[dict[str, str]]],
    bfrag_div1: list[dict[str, Any]],
    any_by_acc: dict[str, dict[str, Any]],
    logger: logging.Logger,
) -> tuple[list[dict[str, Any]], list[str]]:
    cls = target["class_name"]
    panel_dir = PANELS_DIR / f"{cls}__SAME_SP"
    clean_panel_dir(panel_dir)
    entries: list[dict[str, Any]] = []
    bfrag_accs: list[str] = []

    if cls != BFRAG_CLASS:
        exp01_rows = exp01_manifest[cls][:PANEL_K]
        if len(exp01_rows) != PANEL_K:
            raise RuntimeError(f"Expected {PANEL_K} exp-01 REF_05 rows for {cls}, got {len(exp01_rows)}")
        for rank, row in enumerate(exp01_rows, start=1):
            assert int(row["panel_rank"]) == rank, f"Rank mismatch for {cls}: {row['panel_rank']} vs {rank}"
            acc = row["ref_accession"].strip()
            src = EXP01_PANELS_DIR / row["base_accession"].strip() / row["staged_filename"].strip()
            if not src.is_file():
                raise FileNotFoundError(f"Missing exp-01 FASTA: {src}")
            dst = panel_dir / f"{rank:02d}_{acc}.fna"
            shutil.copyfile(src, dst)
            got_sha = sha256_file(dst)
            exp_sha = row["sha256"].strip().lower()
            if got_sha != exp_sha:
                raise RuntimeError(f"SHA-256 mismatch copying exp-01 {cls} {acc}: {got_sha} vs {exp_sha}")
            ok, _, reason = validate_uncompressed_fasta(dst)
            if not ok:
                raise RuntimeError(f"Copied FASTA invalid ({dst.name}): {reason}")
            rec = any_by_acc.get(acc)
            if rec is None:
                raise RuntimeError(f"Accession {acc} ({cls}) missing from assembly_summary_genbank.txt")
            entries.append({
                "target": target,
                "tier": "SAME_SP",
                "panel_rank": rank,
                "rec": rec,
                "ref_accession": acc,
                "selection_source": "exp01_ref05_exact",
                "abs_fasta_path": dst,
                "rel_fasta_path": f"references/panels/{cls}__SAME_SP/{dst.name}",
                "fasta_sha256": got_sha,
            })
        logger.info("Staged %-21s | SAME_SP | 5/5 exact exp-01 REF_05 parity verified.", cls)
    else:
        exp01_rows_by_acc = {r["ref_accession"].strip(): r for r in exp01_manifest[cls]}
        reused = [x for x in bfrag_div1 if x["selection_origin"] == "exp01_reused"]
        scout_new = [x for x in bfrag_div1 if x["selection_origin"] != "exp01_reused"]
        if len(reused) != 4:
            raise RuntimeError(f"Expected 4 exp01_reused B. fragilis Div I assemblies, got {len(reused)}")
        if len(scout_new) < 1:
            raise RuntimeError("No newly verified B. fragilis Div I assemblies available")

        # Keep exact exp-01 panel_rank order for the 4 reused Div I genomes
        reused.sort(key=lambda x: int(exp01_rows_by_acc[x["ref_accession"]]["panel_rank"]))
        # Top 1 newly verified Div I assembly by exact tie-breaker
        scout_new.sort(key=lambda x: candidate_sort_key(any_by_acc[x["ref_accession"]], target["gt_bp"]))
        chosen = reused + [scout_new[0]]
        if len(chosen) != PANEL_K or len({x["ref_accession"] for x in chosen}) != PANEL_K:
            raise RuntimeError(f"Invalid B. fragilis Div I selection: {chosen}")

        for rank, item in enumerate(chosen, start=1):
            acc = item["ref_accession"]
            bfrag_accs.append(acc)
            dst = panel_dir / f"{rank:02d}_{acc}.fna"
            rec = any_by_acc[acc]
            if item["selection_origin"] == "exp01_reused":
                erow = exp01_rows_by_acc[acc]
                src = EXP01_PANELS_DIR / erow["base_accession"].strip() / erow["staged_filename"].strip()
                shutil.copyfile(src, dst)
                got_sha = sha256_file(dst)
                if got_sha != erow["sha256"].strip().lower():
                    raise RuntimeError(f"SHA-256 mismatch copying exp-01 B. fragilis {acc}")
                sel_src = "bfrag_div1_exp01_reused"
            else:
                dl_src = stage_diff_or_scout_fna(acc, cls, rec["ftp_path"], dst)
                got_sha = sha256_file(dst)
                sel_src = f"bfrag_div1_new_{dl_src}"

            ok, _, reason = validate_uncompressed_fasta(dst)
            if not ok:
                raise RuntimeError(f"B. fragilis FASTA invalid ({dst.name}): {reason}")
            entries.append({
                "target": target,
                "tier": "SAME_SP",
                "panel_rank": rank,
                "rec": rec,
                "ref_accession": acc,
                "selection_source": sel_src,
                "abs_fasta_path": dst,
                "rel_fasta_path": f"references/panels/{cls}__SAME_SP/{dst.name}",
                "fasta_sha256": got_sha,
            })
        logger.info("Staged %-21s | SAME_SP | 5/5 Div I purified: %s", cls, bfrag_accs)

    return entries, bfrag_accs


def build_diff_sp_candidates(
    target: dict[str, Any],
    by_gen: dict[int, list[dict[str, Any]]],
    is_named: Any,
    synonyms_for_cls: set[int],
) -> tuple[list[int], dict[int, list[dict[str, Any]]]]:
    sp_t = target["sp_tid"]
    gen_t = target["gen_tid"]
    gt_bp = target["gt_bp"]

    grouped: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for rec in by_gen.get(gen_t, []):
        sp_c = rec["sp_tid"]
        if sp_c is None or sp_c == sp_t:
            continue
        if not is_named(sp_c):
            continue
        if not passes_anti_leakage(rec, target):
            continue
        if not passes_len_ratio(rec, target):
            continue
        if target["cohort_flag"] == "true_cross_species" and sp_c in synonyms_for_cls:
            continue
        grouped[sp_c].append(rec)

    for sp_c in grouped:
        grouped[sp_c].sort(key=lambda r: candidate_sort_key(r, gt_bp))

    sp_list = sorted(grouped.keys())
    rng = random.Random(RANDOM_SEED + target["class_idx"])
    rng.shuffle(sp_list)
    return sp_list, grouped


def select_initial_diff_sp(
    sp_list: list[int],
    grouped: dict[int, list[dict[str, Any]]],
    cls: str,
) -> tuple[list[dict[str, Any]], set[int], set[str]]:
    if not sp_list:
        raise RuntimeError(f"Zero eligible DIFF_SP species for {cls}")
    selected: list[dict[str, Any]] = []
    used_species: set[int] = set()
    used_accs: set[str] = set()

    if len(sp_list) >= PANEL_K:
        for sp_c in sp_list[:PANEL_K]:
            rec = grouped[sp_c][0]
            selected.append(rec)
            used_species.add(sp_c)
            used_accs.add(rec["acc"])
    else:
        # < 5 species: 1 best from each species, plus 2nd best from first shuffled species with >= 2 assemblies
        for sp_c in sp_list:
            rec = grouped[sp_c][0]
            selected.append(rec)
            used_species.add(sp_c)
            used_accs.add(rec["acc"])
        needed = PANEL_K - len(selected)
        for sp_c in sp_list:
            for rec in grouped[sp_c][1:]:
                if needed == 0:
                    break
                if rec["acc"] not in used_accs:
                    selected.append(rec)
                    used_accs.add(rec["acc"])
                    needed -= 1
            if needed == 0:
                break
        if needed > 0:
            raise RuntimeError(f"Insufficient eligible DIFF_SP assemblies for {cls} (short {needed})")

    assert len(selected) == PANEL_K and len(used_accs) == PANEL_K
    return selected, used_species, used_accs


def stage_diff_sp_panel(
    target: dict[str, Any],
    selected: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    cls = target["class_name"]
    panel_dir = PANELS_DIR / f"{cls}__DIFF_SP"
    clean_panel_dir(panel_dir)

    def _stage_one(idx_rec: tuple[int, dict[str, Any]]) -> dict[str, Any]:
        rank, rec = idx_rec
        acc = rec["acc"]
        dst = panel_dir / f"{rank:02d}_{acc}.fna"
        dl_src = stage_diff_or_scout_fna(acc, cls, rec["ftp_path"], dst)
        got_sha = sha256_file(dst)
        return {
            "target": target,
            "tier": "DIFF_SP",
            "panel_rank": rank,
            "rec": rec,
            "ref_accession": acc,
            "selection_source": f"tier_b1_{dl_src}",
            "abs_fasta_path": dst,
            "rel_fasta_path": f"references/panels/{cls}__DIFF_SP/{dst.name}",
            "fasta_sha256": got_sha,
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(MAX_DL_WORKERS, PANEL_K)) as ex:
        entries = list(ex.map(_stage_one, enumerate(selected, start=1)))
    entries.sort(key=lambda e: e["panel_rank"])
    return entries


def pick_replacement(
    sp_list: list[int],
    grouped: dict[int, list[dict[str, Any]]],
    used_species: set[int],
    used_accs: set[str],
    banned_species: set[int],
) -> dict[str, Any] | None:
    # Prefer an unused eligible species first
    for sp_c in sp_list:
        if sp_c in used_species or sp_c in banned_species:
            continue
        for rec in grouped[sp_c]:
            if rec["acc"] not in used_accs:
                return rec
    # Fallback: next unused candidate from non-banned species
    for sp_c in sp_list:
        if sp_c in banned_species:
            continue
        for rec in grouped[sp_c]:
            if rec["acc"] not in used_accs:
                return rec
    return None


def get_tool_versions() -> dict[str, str]:
    versions = {"python": sys.version.split()[0]}
    for tool, args in [("skani", ["skani", "--version"]), ("fastANI", ["fastANI", "--version"])]:
        res = subprocess.run(args, capture_output=True, text=True)
        txt = (res.stdout + " " + res.stderr).strip()
        versions[tool] = txt.splitlines()[0].strip() if txt else "unknown"
    return versions


def check_no_host_leaks(paths: list[Path]) -> None:
    forbidden = get_forbidden_host_tokens()
    leaks: list[str] = []
    for p in paths:
        if not p.is_file():
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for tok in forbidden:
            if tok in txt:
                leaks.append(f"{p.name}:{tok}")
    if leaks:
        raise RuntimeError(f"Host-path tokens detected in outputs: {leaks}")


def main() -> int:
    logger = setup_logger()
    t_start = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PANELS_DIR.mkdir(parents=True, exist_ok=True)

    targets = load_targets(logger)
    exp01_manifest = load_exp01_manifest()
    synonyms_by_cls, bfrag_div1 = load_scout_info(logger)

    # Extra accessions that must be indexed regardless of any metadata drift
    extra_accs: set[str] = set()
    for t in targets:
        cls = t["class_name"]
        if cls != BFRAG_CLASS:
            for r in exp01_manifest[cls][:PANEL_K]:
                extra_accs.add(r["ref_accession"].strip())
    for item in bfrag_div1:
        extra_accs.add(item["ref_accession"])

    tax = load_taxonomy(logger)
    hq_records, any_by_acc = stream_assembly_summary(targets, tax, extra_accs, logger)

    # Index HQ records by genus taxid
    by_gen: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for rec in hq_records:
        if rec["gen_tid"] is not None:
            by_gen[rec["gen_tid"]].append(rec)

    all_entries: list[dict[str, Any]] = []
    replacements: list[dict[str, Any]] = []
    bfrag_div1_chosen: list[str] = []
    audit_rows: list[dict[str, Any]] = []

    for target in targets:
        cls = target["class_name"]
        safe_cls = cls.replace(" ", "_")

        # 1) Build & stage SAME_SP panel
        same_entries, bfrag_accs = build_same_sp_panel(
            target, exp01_manifest, bfrag_div1, any_by_acc, logger
        )
        if cls == BFRAG_CLASS:
            bfrag_div1_chosen = bfrag_accs

        # 2) Build & stage DIFF_SP panel
        sp_list, grouped = build_diff_sp_candidates(
            target, by_gen, tax["is_named_species"], synonyms_by_cls.get(cls, set())
        )
        selected_diff, used_species, used_accs = select_initial_diff_sp(sp_list, grouped, cls)
        diff_entries = stage_diff_sp_panel(target, selected_diff)
        logger.info(
            "Staged %-21s | DIFF_SP | pool_sp=%2d | selected_sp=%d | cohort=%s",
            cls,
            len(sp_list),
            len({e["rec"]["sp_tid"] for e in diff_entries}),
            target["cohort_flag"],
        )

        # 3) Profile GT distances & apply automatic synonym guard on true_cross_species DIFF_SP
        banned_species: set[int] = set()
        for guard_iter in range(10):
            combined = same_entries + diff_entries
            gt_dists = run_distance_suite(target["gt_fasta"], combined, f"{safe_cls}_gt_i{guard_iter}")

            violators = []
            if target["cohort_flag"] == "true_cross_species":
                for e in diff_entries:
                    d = gt_dists[e["ref_accession"]]
                    s_ani = d["skani_ani"]
                    f_ani = d["fastani_ani"]
                    if (s_ani is not None and s_ani >= 95.0) or (f_ani is not None and f_ani >= 95.0):
                        violators.append((e, d))

            if not violators:
                break

            for e, d in violators:
                old_acc = e["ref_accession"]
                old_rec = e["rec"]
                old_sp_tid = old_rec["sp_tid"]
                banned_species.add(old_sp_tid)
                repl = pick_replacement(sp_list, grouped, used_species, used_accs, banned_species)
                if repl is None:
                    raise RuntimeError(
                        f"Synonym guard exhausted eligible replacements for {cls} after removing {old_acc}"
                    )
                e["abs_fasta_path"].unlink(missing_ok=True)
                new_acc = repl["acc"]
                new_dst = PANELS_DIR / f"{cls}__DIFF_SP" / f"{e['panel_rank']:02d}_{new_acc}.fna"
                dl_src = stage_diff_or_scout_fna(new_acc, cls, repl["ftp_path"], new_dst)
                used_accs.add(new_acc)
                used_species.add(repl["sp_tid"])
                replacements.append({
                    "class_name": cls,
                    "panel_rank": e["panel_rank"],
                    "removed_accession": old_acc,
                    "removed_species": old_rec["sp_name"] or old_rec["org_name"],
                    "removed_skani_ani": fmt_opt(d["skani_ani"], 2),
                    "removed_fastani_ani": fmt_opt(d["fastani_ani"], 4),
                    "replacement_accession": new_acc,
                    "replacement_species": repl["sp_name"] or repl["org_name"],
                    "reason": "unexpected_ge95_ani_synonym",
                })
                logger.warning(
                    "Synonym guard replaced %s %s (%s, skani=%s, fastANI=%s) -> %s (%s)",
                    cls,
                    old_acc,
                    old_rec["sp_name"],
                    fmt_opt(d["skani_ani"], 2),
                    fmt_opt(d["fastani_ani"], 4),
                    new_acc,
                    repl["sp_name"],
                )
                e["rec"] = repl
                e["ref_accession"] = new_acc
                e["selection_source"] = f"tier_b1_repl_{dl_src}"
                e["abs_fasta_path"] = new_dst
                e["rel_fasta_path"] = f"references/panels/{cls}__DIFF_SP/{new_dst.name}"
                e["fasta_sha256"] = sha256_file(new_dst)
        else:
            raise RuntimeError(f"Synonym guard failed to converge for {cls}")

        # 4) Profile Draft distances for all 10 staged genomes
        combined = same_entries + diff_entries
        draft_dists = run_distance_suite(target["draft_fasta"], combined, f"{safe_cls}_draft")

        # 5) Attach metrics and run 4-key anti-leakage audit
        leak_counts = Counter()
        for e in combined:
            acc = e["ref_accession"]
            e["gt_dist"] = gt_dists[acc]
            e["draft_dist"] = draft_dists[acc]
            chk = check_anti_leakage(e["rec"], target)
            for k, v in chk.items():
                if v:
                    leak_counts[k] += 1
            e["anti_leakage_ok"] = not any(chk.values())

        total_leaks = sum(leak_counts.values())
        audit_rows.append({
            "class_name": cls,
            "target_species": target["species_name"],
            "target_base_accession": target["base_accession"],
            "excluded_paired_bases": ",".join(sorted(target["paired_bases"])),
            "excluded_bioprojects": ",".join(sorted(target["bioprojects"])),
            "excluded_biosamples": ",".join(sorted(target["biosamples"])),
            "n_same_sp_checked": len(same_entries),
            "n_diff_sp_checked": len(diff_entries),
            "base_acc_leaks": leak_counts["base_acc_leak"],
            "mirror_leaks": leak_counts["mirror_leak"],
            "bioproject_leaks": leak_counts["bioproject_leak"],
            "biosample_leaks": leak_counts["biosample_leak"],
            "total_leaks": total_leaks,
        })
        all_entries.extend(combined)

    # -----------------------------------------------------------------------
    # Hard Assertions
    # -----------------------------------------------------------------------
    assert len(all_entries) == 130, f"Expected 130 panel entries, got {len(all_entries)}"
    same_all = [e for e in all_entries if e["tier"] == "SAME_SP"]
    diff_true = [
        e for e in all_entries
        if e["tier"] == "DIFF_SP" and e["target"]["cohort_flag"] == "true_cross_species"
    ]
    assert len(same_all) == 65
    assert len(diff_true) == 60

    same_failures = []
    for e in same_all:
        s_ani = e["gt_dist"]["skani_ani"]
        s_af = e["gt_dist"]["skani_af_query"]
        if s_ani is None or s_ani < 95.0 or s_af is None or s_af < 50.0:
            same_failures.append((e["target"]["class_name"], e["ref_accession"], s_ani, s_af))
    if same_failures:
        raise AssertionError(f"SAME_SP ANI/AF assertion failed: {same_failures}")

    diff_failures = []
    for e in diff_true:
        s_ani = e["gt_dist"]["skani_ani"]
        f_ani = e["gt_dist"]["fastani_ani"]
        if (s_ani is not None and s_ani >= 95.0) or (f_ani is not None and f_ani >= 95.0):
            diff_failures.append((e["target"]["class_name"], e["ref_accession"], s_ani, f_ani))
    if diff_failures:
        raise AssertionError(f"DIFF_SP <95% ANI assertion failed: {diff_failures}")

    leak_failures = [e["ref_accession"] for e in all_entries if not e["anti_leakage_ok"]]
    if leak_failures:
        raise AssertionError(f"4-key anti-leakage violations: {leak_failures}")

    # Verify disk files (130 real non-symlink .fna, exact 5 per panel dir)
    panel_dirs = sorted(p for p in PANELS_DIR.iterdir() if p.is_dir())
    assert len(panel_dirs) == 26, f"Expected 26 panel dirs, got {len(panel_dirs)}"
    for pd in panel_dirs:
        assert not pd.is_symlink(), f"Panel dir is symlink: {pd}"
        fnas = sorted(pd.iterdir())
        assert len(fnas) == PANEL_K, f"Expected {PANEL_K} files in {pd.name}, got {len(fnas)}"
        for f in fnas:
            ok, _, reason = validate_uncompressed_fasta(f)
            assert ok, f"Panel FASTA invalid {pd.name}/{f.name}: {reason}"

    # Verify 12/13 exp-01 REF_05 exact parity
    for target in targets:
        cls = target["class_name"]
        if cls == BFRAG_CLASS:
            continue
        got_accs = [
            e["ref_accession"]
            for e in sorted(all_entries, key=lambda x: x["panel_rank"])
            if e["target"]["class_name"] == cls and e["tier"] == "SAME_SP"
        ]
        exp_accs = [r["ref_accession"].strip() for r in exp01_manifest[cls][:PANEL_K]]
        assert got_accs == exp_accs, f"exp-01 REF_05 parity mismatch for {cls}: {got_accs} vs {exp_accs}"

    logger.info("ALL HARD ASSERTIONS PASSED: 65/65 SAME_SP, 60/60 true DIFF_SP, 0/130 leaks, 130/130 real .fna, 12/13 exp-01 parity.")

    # -----------------------------------------------------------------------
    # Write Outputs in results/02_panel_construction/
    # -----------------------------------------------------------------------
    manifest_path = OUT_DIR / "panel_manifest.tsv"
    manifest_cols = [
        "class_idx", "phylum", "class_name", "target_species",
        "target_base_accession", "target_gt_accession", "target_draft_accession",
        "tier", "cohort_flag", "panel_rank",
        "ref_accession", "ref_base_accession", "ref_species_taxid",
        "ref_species_name", "ref_genus_name",
        "ref_bioproject", "ref_biosample", "ref_assembly_level",
        "ref_contigs", "ref_bp", "len_ratio", "selection_source",
        "skani_ani", "skani_af_ref", "skani_af_query",
        "skani_slow_ani", "skani_slow_af_ref", "skani_slow_af_query",
        "fastani_ani", "fastani_af", "fastani_mapped_frags", "fastani_total_frags",
        "draft_skani_ani", "draft_skani_af_query",
        "draft_skani_slow_ani", "draft_skani_slow_af_query",
        "draft_fastani_ani", "draft_fastani_af",
        "anti_leakage_ok", "fasta_sha256", "rel_fasta_path",
    ]
    all_entries.sort(key=lambda e: (e["target"]["class_idx"], 0 if e["tier"] == "SAME_SP" else 1, e["panel_rank"]))
    with manifest_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=manifest_cols, delimiter="\t")
        w.writeheader()
        for e in all_entries:
            t = e["target"]
            r = e["rec"]
            gd = e["gt_dist"]
            dd = e["draft_dist"]
            ratio = r["ref_bp"] / t["gt_bp"]
            w.writerow({
                "class_idx": t["class_idx"],
                "phylum": t["phylum"],
                "class_name": t["class_name"],
                "target_species": t["species_name"],
                "target_base_accession": t["base_accession"],
                "target_gt_accession": t["gt_accession"],
                "target_draft_accession": t["draft_accession"],
                "tier": e["tier"],
                "cohort_flag": t["cohort_flag"],
                "panel_rank": e["panel_rank"],
                "ref_accession": e["ref_accession"],
                "ref_base_accession": r["base_acc"],
                "ref_species_taxid": r["sp_tid"] if r["sp_tid"] is not None else "",
                "ref_species_name": r["sp_name"] or r["org_name"],
                "ref_genus_name": r["gen_name"],
                "ref_bioproject": r["bioproject"],
                "ref_biosample": r["biosample"],
                "ref_assembly_level": r["asm_level"],
                "ref_contigs": r["contigs"],
                "ref_bp": r["ref_bp"],
                "len_ratio": f"{ratio:.6f}",
                "selection_source": e["selection_source"],
                "skani_ani": fmt_opt(gd["skani_ani"], 2),
                "skani_af_ref": fmt_opt(gd["skani_af_ref"], 2),
                "skani_af_query": fmt_opt(gd["skani_af_query"], 2),
                "skani_slow_ani": fmt_opt(gd["skani_slow_ani"], 2),
                "skani_slow_af_ref": fmt_opt(gd["skani_slow_af_ref"], 2),
                "skani_slow_af_query": fmt_opt(gd["skani_slow_af_query"], 2),
                "fastani_ani": fmt_opt(gd["fastani_ani"], 4),
                "fastani_af": fmt_opt(gd["fastani_af"], 2),
                "fastani_mapped_frags": fmt_opt(gd["fastani_mapped_frags"]),
                "fastani_total_frags": fmt_opt(gd["fastani_total_frags"]),
                "draft_skani_ani": fmt_opt(dd["skani_ani"], 2),
                "draft_skani_af_query": fmt_opt(dd["skani_af_query"], 2),
                "draft_skani_slow_ani": fmt_opt(dd["skani_slow_ani"], 2),
                "draft_skani_slow_af_query": fmt_opt(dd["skani_slow_af_query"], 2),
                "draft_fastani_ani": fmt_opt(dd["fastani_ani"], 4),
                "draft_fastani_af": fmt_opt(dd["fastani_af"], 2),
                "anti_leakage_ok": "true" if e["anti_leakage_ok"] else "false",
                "fasta_sha256": e["fasta_sha256"],
                "rel_fasta_path": e["rel_fasta_path"],
            })

    summary_path = OUT_DIR / "panel_summary_by_class_tier.tsv"
    summary_cols = [
        "class_name", "target_species", "tier", "cohort_flag",
        "n_genomes", "n_distinct_species",
        "skani_detected_count", "skani_min_ani", "skani_med_ani", "skani_max_ani",
        "skani_min_af_query", "skani_med_af_query", "skani_max_af_query",
        "skani_slow_detected_count", "skani_slow_med_ani",
        "fastani_detected_count", "fastani_min_ani", "fastani_med_ani", "fastani_max_ani",
        "fastani_min_af", "fastani_med_af", "fastani_max_af",
        "len_ratio_min", "len_ratio_med", "len_ratio_max",
        "anti_leakage_violations",
    ]
    summary_rows: list[dict[str, Any]] = []
    for target in targets:
        cls = target["class_name"]
        for tier in ("SAME_SP", "DIFF_SP"):
            grp = [e for e in all_entries if e["target"]["class_name"] == cls and e["tier"] == tier]
            s_vals = [e["gt_dist"]["skani_ani"] for e in grp if e["gt_dist"]["skani_ani"] is not None]
            s_afs = [e["gt_dist"]["skani_af_query"] for e in grp if e["gt_dist"]["skani_af_query"] is not None]
            ss_vals = [e["gt_dist"]["skani_slow_ani"] for e in grp if e["gt_dist"]["skani_slow_ani"] is not None]
            f_vals = [e["gt_dist"]["fastani_ani"] for e in grp if e["gt_dist"]["fastani_ani"] is not None]
            f_afs = [e["gt_dist"]["fastani_af"] for e in grp if e["gt_dist"]["fastani_af"] is not None]
            lrs = [e["rec"]["ref_bp"] / target["gt_bp"] for e in grp]
            n_sp = len({e["rec"]["sp_tid"] for e in grp if e["rec"]["sp_tid"] is not None})
            n_leaks = sum(1 for e in grp if not e["anti_leakage_ok"])
            summary_rows.append({
                "class_name": cls,
                "target_species": target["species_name"],
                "tier": tier,
                "cohort_flag": target["cohort_flag"],
                "n_genomes": len(grp),
                "n_distinct_species": n_sp,
                "skani_detected_count": len(s_vals),
                "skani_min_ani": fmt_opt(min(s_vals) if s_vals else None, 2),
                "skani_med_ani": fmt_opt(statistics.median(s_vals) if s_vals else None, 2),
                "skani_max_ani": fmt_opt(max(s_vals) if s_vals else None, 2),
                "skani_min_af_query": fmt_opt(min(s_afs) if s_afs else None, 2),
                "skani_med_af_query": fmt_opt(statistics.median(s_afs) if s_afs else None, 2),
                "skani_max_af_query": fmt_opt(max(s_afs) if s_afs else None, 2),
                "skani_slow_detected_count": len(ss_vals),
                "skani_slow_med_ani": fmt_opt(statistics.median(ss_vals) if ss_vals else None, 2),
                "fastani_detected_count": len(f_vals),
                "fastani_min_ani": fmt_opt(min(f_vals) if f_vals else None, 4),
                "fastani_med_ani": fmt_opt(statistics.median(f_vals) if f_vals else None, 4),
                "fastani_max_ani": fmt_opt(max(f_vals) if f_vals else None, 4),
                "fastani_min_af": fmt_opt(min(f_afs) if f_afs else None, 2),
                "fastani_med_af": fmt_opt(statistics.median(f_afs) if f_afs else None, 2),
                "fastani_max_af": fmt_opt(max(f_afs) if f_afs else None, 2),
                "len_ratio_min": f"{min(lrs):.4f}",
                "len_ratio_med": f"{statistics.median(lrs):.4f}",
                "len_ratio_max": f"{max(lrs):.4f}",
                "anti_leakage_violations": n_leaks,
            })

    with summary_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=summary_cols, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    audit_path = OUT_DIR / "anti_leakage_audit.tsv"
    audit_cols = [
        "class_name", "target_species", "target_base_accession",
        "excluded_paired_bases", "excluded_bioprojects", "excluded_biosamples",
        "n_same_sp_checked", "n_diff_sp_checked",
        "base_acc_leaks", "mirror_leaks", "bioproject_leaks", "biosample_leaks", "total_leaks",
    ]
    with audit_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=audit_cols, delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    repl_path = OUT_DIR / "replacements_log.tsv"
    repl_cols = [
        "class_name", "panel_rank", "removed_accession", "removed_species",
        "removed_skani_ani", "removed_fastani_ani",
        "replacement_accession", "replacement_species", "reason",
    ]
    with repl_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=repl_cols, delimiter="\t")
        w.writeheader()
        w.writerows(replacements)

    provenance_path = OUT_DIR / "provenance.json"
    scripts_sha = {
        "scripts/02_panel_construction/build_exp02_panels.py": sha256_file(Path(__file__).resolve())
    }
    targets_sha = {}
    for t in targets:
        targets_sha[f"data/targets/draft/{t['draft_accession']}.fna"] = t["draft_sha256"]
        targets_sha[f"data/targets/ground_truth/{t['gt_accession']}.fna"] = t["gt_sha256"]
    manifests_sha = {
        "data/targets/verified_13_targets.tsv": sha256_file(VERIFIED_TARGETS_TSV),
        "results/02_panel_construction/panel_manifest.tsv": sha256_file(manifest_path),
        "results/02_panel_construction/panel_summary_by_class_tier.tsv": sha256_file(summary_path),
        "results/02_panel_construction/anti_leakage_audit.tsv": sha256_file(audit_path),
        "results/02_panel_construction/replacements_log.tsv": sha256_file(repl_path),
    }
    provenance = {
        "experiment": "exp-02-phylogenetic-distance",
        "phase": "",
        "seed": RANDOM_SEED,
        "panel_size_k": PANEL_K,
        "n_classes": 13,
        "n_panels": 26,
        "n_panel_genomes": 130,
        "n_synonym_replacements": len(replacements),
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "tool_versions": get_tool_versions(),
        "exp01_ref05_parity_12_of_13": True,
        "bacteroidia_div1_accessions": bfrag_div1_chosen,
        "clonal_genus_control_class": CLONAL_CONTROL_CLASS,
        "excluded_synonym_species_taxids": {
            k: sorted(v) for k, v in sorted(synonyms_by_cls.items())
        },
        "scripts_sha256": scripts_sha,
        "targets_sha256": targets_sha,
        "manifests_sha256": manifests_sha,
        "host_path_audit": "clean",
    }
    provenance_path.write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")

    check_no_host_leaks([
        Path(__file__).resolve(),
        manifest_path,
        summary_path,
        audit_path,
        repl_path,
        provenance_path,
    ])
    logger.info(
        "Completed panel construction in %.1fs (%d replacements). Outputs written to results/02_panel_construction/.",
        time.time() - t_start,
        len(replacements),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
