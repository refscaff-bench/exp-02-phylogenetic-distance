#!/usr/bin/env bash
set -euo pipefail

# Portable udocker launcher for RefScaff-Bench Exp 02 (core-framework v1.0.1)
# Supports: --smoke | --dry-run | --production | --unlock
# Zero hardcoded host paths; resolves workspace paths dynamically from REPO_DIR.

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

MODE=""
CORES=8
DO_UNLOCK=0
USE_SYSTEMD=1

CORE_IMAGE="${CORE_IMAGE:-ghcr.io/refscaff-bench/core-framework:1.0.1}"
CORE_CONTAINER="${CORE_CONTAINER:-refscaff-core-v1-0-1}"

usage() {
    cat <<EOF
Usage: $(basename "$0") [MODE] [OPTIONS]

Modes (choose one, or pass --unlock standalone):
  --smoke          Run 1-Class (Chlamydiia SAME_SP + DIFF_SP = 6 jobs) smoke test
  --dry-run        Validate full 78-job production config & Snakemake DAG in udocker
  --production     Execute full 13-Class x 2-tier (78-job) production benchmark

Options:
  --cores <N>      Total CPU cores passed to Snakemake (default: 8)
  --unlock         Unlock Snakemake workdir before running (or standalone to unlock & exit)
  --no-systemd     Disable systemd-run --user --scope memory/nice wrapper
  -h, --help       Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --smoke)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="smoke"; shift ;;
        --dry-run)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="dry-run"; shift ;;
        --production)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="production"; shift ;;
        --cores)
            [[ $# -lt 2 ]] && { echo "ERROR: --cores requires an integer." >&2; exit 2; }
            CORES="$2"; shift 2 ;;
        --unlock)
            DO_UNLOCK=1; shift ;;
        --no-systemd)
            USE_SYSTEMD=0; shift ;;
        -h|--help)
            usage; exit 0 ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ -z "$MODE" && "$DO_UNLOCK" -eq 0 ]]; then
    echo "ERROR: Must specify one of --smoke, --dry-run, --production, or --unlock." >&2
    usage >&2; exit 2
fi

if ! [[ "$CORES" =~ ^[0-9]+$ ]] || [[ "$CORES" -lt 1 ]]; then
    echo "ERROR: --cores must be a positive integer (got '$CORES')." >&2; exit 2
fi

UDOCKER_DIR="${UDOCKER_DIR:-$REPO_DIR/logs/03_scaffolding/.udocker}"
export UDOCKER_DIR

if [[ -z "${TMPDIR:-}" || "${TMPDIR}" == "/tmp" ]]; then
    TMPDIR="$REPO_DIR/logs/03_scaffolding/tmp"
fi
export TMPDIR

UDOCKER_BIN="$(command -v udocker)"
PYTHON_BIN="$(command -v python3)"

mkdir -p "$UDOCKER_DIR" "$TMPDIR" "$REPO_DIR/logs/03_scaffolding" "$REPO_DIR/results/03_scaffolding"
CONTAINER_TMP="$TMPDIR/refscaff_exp02_${MODE:-unlock}_$$"
mkdir -p "$CONTAINER_TMP"
cleanup_tmp() {
    rm -rf "$CONTAINER_TMP"
    if [[ "$MODE" == "dry-run" && -n "${DRYRUN_RESULTS_DIR:-}" && -d "${DRYRUN_RESULTS_DIR}" ]]; then
        rm -rf "${DRYRUN_RESULTS_DIR}"
    fi
}
trap cleanup_tmp EXIT

if ! "$UDOCKER_BIN" inspect "$CORE_CONTAINER" >/dev/null 2>&1; then
    echo "[exp-02] Container '$CORE_CONTAINER' not found in $UDOCKER_DIR; pulling/creating from $CORE_IMAGE..."
    if ! "$UDOCKER_BIN" images | awk '{print $1":"$2}' | grep -Fxq "$CORE_IMAGE"; then
        "$UDOCKER_BIN" pull "$CORE_IMAGE"
    fi
    "$UDOCKER_BIN" create --name="$CORE_CONTAINER" "$CORE_IMAGE"
fi

DATA_DIR="$REPO_DIR/data"
CONFIG_DIR="$REPO_DIR/config/03_scaffolding"
if [[ ! -f "$CONFIG_DIR/config.yaml" || ! -f "$CONFIG_DIR/samples.tsv" ]]; then
    "$PYTHON_BIN" "$REPO_DIR/scripts/03_scaffolding/prepare_scaffolding_configs.py"
fi

if [[ "$MODE" == "smoke" ]]; then
    CFG_FILE="/config/smoke_config.yaml"
    RESULTS_DIR="$REPO_DIR/logs/03_scaffolding/smoke_results"
    rm -rf "$RESULTS_DIR"
    mkdir -p "$RESULTS_DIR"
elif [[ "$MODE" == "dry-run" ]]; then
    CFG_FILE="/config/config.yaml"
    DRYRUN_RESULTS_DIR="$REPO_DIR/logs/03_scaffolding/dryrun_results_$$"
    RESULTS_DIR="$DRYRUN_RESULTS_DIR"
    mkdir -p "$RESULTS_DIR"
else
    CFG_FILE="/config/config.yaml"
    RESULTS_DIR="$REPO_DIR/results/03_scaffolding"
    mkdir -p "$RESULTS_DIR"
fi

echo "[exp-02] Mode           : ${MODE:-unlock-only}"
echo "[exp-02] Config         : $CFG_FILE"
echo "[exp-02] Cores          : $CORES"
echo "[exp-02] UDOCKER_DIR    : $UDOCKER_DIR"
echo "[exp-02] Container      : $CORE_CONTAINER ($CORE_IMAGE)"
echo "[exp-02] Mount /results : $RESULTS_DIR"

COMMON_UDOCKER_ARGS=(
    -v "$CONFIG_DIR:/config"
    -v "$DATA_DIR:/data"
    -v "$RESULTS_DIR:/results"
    -v "$CONTAINER_TMP:/tmp"
    -e "JAVA_TOOL_OPTIONS=-Xmx8G"
    -e "TINI_SUBREAPER=true"
    -e "TMPDIR=/tmp"
    -e "REFSCFF_CONDA_PREFIX=/opt/snakemake_conda"
    -e "REFSCFF_TOOLS_DIR=/opt/refscaff-bench/tools"
)

if [[ "$DO_UNLOCK" -eq 1 ]]; then
    UNLOCK_CFG="$CFG_FILE"
    if [[ -f "$RESULTS_DIR/provenance/resolved_config.yaml" ]]; then
        UNLOCK_CFG="/results/provenance/resolved_config.yaml"
    fi
    mkdir -p "$RESULTS_DIR/work"
    "$UDOCKER_BIN" run \
        "${COMMON_UDOCKER_ARGS[@]}" \
        --entrypoint=/opt/conda/envs/orchestrator/bin/snakemake \
        "$CORE_CONTAINER" \
        -s /opt/refscaff-bench/workflow/Snakefile \
        --configfile "$UNLOCK_CFG" \
        --directory /results/work \
        --unlock
    echo "[exp-02] Unlock completed."
    [[ -z "$MODE" ]] && exit 0
fi

WRAPPER_CMD=()
if [[ "$MODE" != "dry-run" && "$USE_SYSTEMD" -eq 1 ]]; then
    if command -v systemd-run >/dev/null 2>&1 && systemd-run --user --scope true >/dev/null 2>&1; then
        WRAPPER_CMD=(systemd-run --user --scope -p MemoryHigh=20G -p MemoryMax=23G nice -n 19)
        echo "[exp-02] Resource guard : systemd-run --user --scope (MemoryHigh=20G, MemoryMax=23G, nice=19)"
    else
        WRAPPER_CMD=(nice -n 19)
    fi
fi

if [[ "$MODE" == "dry-run" ]]; then
    "$UDOCKER_BIN" run "${COMMON_UDOCKER_ARGS[@]}" "$CORE_CONTAINER" \
        validate --config "$CFG_FILE" --no-dag
    "$UDOCKER_BIN" run "${COMMON_UDOCKER_ARGS[@]}" "$CORE_CONTAINER" \
        run --config "$CFG_FILE" --conda-prefix /opt/snakemake_conda --cores "$CORES" --dry-run --keep-going
else
    "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run "${COMMON_UDOCKER_ARGS[@]}" "$CORE_CONTAINER" \
        run --config "$CFG_FILE" --conda-prefix /opt/snakemake_conda --cores "$CORES" --keep-going
fi
