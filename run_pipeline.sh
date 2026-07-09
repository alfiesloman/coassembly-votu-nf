#!/bin/bash
# ============================================================
# run_pipeline.sh — launcher for coassembly-votu-nf
# ============================================================

module load Java/21.0.2

# Tower token: export it in your shell before running; do NOT hardcode.
#   export TOWER_ACCESS_TOKEN="..."
export NXF_CONDA_CACHEDIR="/mnt/scratch/users/as3243/.conda_cache/nextflow"
mkdir -p "$NXF_CONDA_CACHEDIR"

set -euo pipefail

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; BLUE='\033[0;34m'; NC='\033[0m'
log_info()  { echo -e "${GREEN}[INFO]${NC} $1"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC} $1"; }
log_error() { echo -e "${RED}[ERROR]${NC} $1"; }

# Defaults
SAMPLESHEET="samplesheet.csv"
OUTPUT_DIR="results_$(date +%Y%m%d_%H%M%S)"
PROFILE="viking2"
RESUME=""
DRY_RUN=false
NF_EXTRA_ARGS=()

print_usage() {
    cat << EOF
USAGE: $0 [OPTIONS] [NEXTFLOW_FLAGS]

OPTIONS:
    -s, --samplesheet FILE  Samplesheet CSV (default: samplesheet.csv)
    -o, --output DIR        Output directory (default: results_TIMESTAMP)
    -p, --profile PROF      Nextflow profile (default: viking2)
    -r, --resume            Resume previous run
    -n, --dry-run           Show command but do not run
    -h, --help              Show help

Any other flags (e.g. -with-tower, -name "run1") pass straight to Nextflow.

EXAMPLES:
    $0 -s samplesheet.csv -o results -with-tower
    $0 -r                 # resume latest
EOF
}

while [[ "$#" -gt 0 ]]; do
    case "$1" in
        -s|--samplesheet) SAMPLESHEET="$2"; shift 2 ;;
        -o|--output)      OUTPUT_DIR="$2";  shift 2 ;;
        -p|--profile)     PROFILE="$2";     shift 2 ;;
        -r|--resume)      RESUME="-resume"; shift 1 ;;
        -n|--dry-run)     DRY_RUN=true;     shift 1 ;;
        -h|--help)        print_usage; exit 0 ;;
        *) log_warn "Passing to Nextflow: $1"; NF_EXTRA_ARGS+=("$1"); shift 1 ;;
    esac
done

# Guard: -with-tower needs a token
if [[ "${NF_EXTRA_ARGS[*]:-}" =~ "-with-tower" ]]; then
    if [ -z "${TOWER_ACCESS_TOKEN:-}" ]; then
        log_error "-with-tower given but TOWER_ACCESS_TOKEN is not set."
        log_error "Run: export TOWER_ACCESS_TOKEN=\"your_token\""
        exit 1
    fi
    export TOWER_ACCESS_TOKEN
    log_info "TOWER_ACCESS_TOKEN found (length ${#TOWER_ACCESS_TOKEN})."
fi

echo -e "${BLUE}=========================================="
echo "  COASSEMBLY vOTU PIPELINE"
echo -e "==========================================${NC}"
log_info "Samplesheet : $SAMPLESHEET"
log_info "Output      : $OUTPUT_DIR"
log_info "Profile     : $PROFILE"
log_info "Resume      : ${RESUME:-false}"
echo "------------------------------------------"

NF_CMD=( run main.nf -profile "$PROFILE"
         --samplesheet "$SAMPLESHEET"
         --outdir "$OUTPUT_DIR" )
[ -n "$RESUME" ] && NF_CMD+=( "$RESUME" )
NF_CMD+=( "${NF_EXTRA_ARGS[@]}" )

if [ "$DRY_RUN" = true ]; then
    log_warn "DRY RUN — not executing."
    echo -e "${BLUE}nextflow ${NF_CMD[*]}${NC}"
    exit 0
fi

log_info "Executing:"
echo -e "${BLUE}nextflow ${NF_CMD[*]}${NC}"
echo "------------------------------------------"
nextflow "${NF_CMD[@]}"

status=$?
if [ $status -eq 0 ]; then
    log_info "Pipeline finished successfully. Results: ${YELLOW}$OUTPUT_DIR${NC}"
else
    log_error "Pipeline FAILED (exit $status)"; exit $status
fi
