#!/usr/bin/env bash
# =============================================================================
#  submit_all.sh - one driver for the whole AuxT in silico pipeline on Arrhenius.
#
#  Stages, in dependency order:
#    configs    generate RFAA configs and joblists                 (login node)
#    rfaa-apo   RFAA apo monomer + dimer, replicate seeds          (GPU array)
#    rfaa-holo  RFAA holo, 4 ligands x 2 states x seeds            (GPU array)
#    analysis   apo vs holo with decomposition and null            (CPU)
#    homologs   AuxT vs the new Foldseek hits                      (CPU)
#    poses      split complexes into receptor + ligand             (CPU)
#    rescore    smina rescoring and ligand efficiency              (CPU)
#    tables     manuscript-ready tables                            (CPU)
#
#  Usage:
#    bash submit_all.sh --dry-run                 # print every sbatch, submit nothing
#    bash submit_all.sh --stage rfaa-apo          # the dimer question, cheapest route
#    bash submit_all.sh --stage analysis --local  # run here, no SLURM
#    bash submit_all.sh                           # everything, chained with afterok
#
#  Options:
#    --dry-run        print the commands and exit
#    --local          run stages in this shell instead of submitting
#    --stage NAME     one stage only (repeatable)
#    --from NAME      this stage and everything after it
#    --seeds "1 2 3"  replicate seeds
#    --no-chain       submit without afterok dependencies
# =============================================================================
set -euo pipefail

PIPE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PIPE_ROOT
# shellcheck source=/dev/null
source "$PIPE_ROOT/lib/common.sh"

ALL_STAGES=(configs rfaa-apo rfaa-holo analysis homologs poses rescore tables)
WANT=()
CHAIN=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run) DRY_RUN=1; shift ;;
        --local)   LOCAL_RUN=1; shift ;;
        --stage)   WANT+=("$2"); shift 2 ;;
        --from)
            found=0
            for s in "${ALL_STAGES[@]}"; do
                [[ "$s" == "$2" ]] && found=1
                [[ "$found" == "1" ]] && WANT+=("$s")
            done
            [[ "$found" == "1" ]] || die "unknown stage: $2"
            shift 2 ;;
        --seeds)   SEEDS="$2"; shift 2 ;;
        --no-chain) CHAIN=0; shift ;;
        -h|--help) sed -n '2,40p' "$0"; exit 0 ;;
        *) die "unknown option: $1" ;;
    esac
done
export DRY_RUN LOCAL_RUN SEEDS
[[ ${#WANT[@]} -eq 0 ]] && WANT=("${ALL_STAGES[@]}")

wants() { for s in "${WANT[@]}"; do [[ "$s" == "$1" ]] && return 0; done; return 1; }

log "pipeline root : $PIPE_ROOT"
log "stages        : ${WANT[*]}"
log "seeds         : $SEEDS"
log "accounts      : GPU $ACCOUNT_GPU / CPU $ACCOUNT_CPU"
[[ "$DRY_RUN"   == "1" ]] && log "DRY RUN: nothing will be submitted"
[[ "$LOCAL_RUN" == "1" ]] && log "LOCAL: running in this shell"

JID_APO="" JID_HOLO="" JID_ANALYSIS="" JID_POSES=""

# --------------------------------------------------------------------------- #
# configs
# --------------------------------------------------------------------------- #
if wants configs; then
    log "--- configs ---"
    if [[ "$DRY_RUN" == "1" ]]; then
        log "would run: python 01_rfaa_modelling/make_configs.py --seeds $SEEDS"
    else
        ( activate_prefix "$ENV_ANALYSIS" 2>/dev/null || true
          python "$PIPE_ROOT/01_rfaa_modelling/make_configs.py" --seeds $SEEDS )
    fi
fi

count_jobs() {
    local f="$PIPE_ROOT/01_rfaa_modelling/configs/joblist_$1.txt"
    [[ -f "$f" ]] && wc -l < "$f" | tr -d ' ' || echo 0
}

# --------------------------------------------------------------------------- #
# RFAA apo - the stage that answers the dimer question
# --------------------------------------------------------------------------- #
if wants rfaa-apo; then
    log "--- RFAA apo ---"
    n=$(count_jobs apo)
    if [[ "$n" == "0" ]]; then
        log "no apo joblist; run the configs stage first"
    else
        log "$n apo jobs"
        JID_APO=$(submit "auxt_rfaa_apo" "$ACCOUNT_GPU" "$GPU_PARTITION" \
            "$RFAA_TIME" "$RFAA_CPUS" "$RFAA_MEM" "$GPU_REQUEST --array=1-$n" \
            "bash $PIPE_ROOT/01_rfaa_modelling/rfaa_array.sbatch $PIPE_ROOT/01_rfaa_modelling/configs/joblist_apo.txt")
    fi
fi

# --------------------------------------------------------------------------- #
# RFAA holo
# --------------------------------------------------------------------------- #
if wants rfaa-holo; then
    log "--- RFAA holo ---"
    n=$(count_jobs holo)
    if [[ "$n" == "0" ]]; then
        log "no holo joblist; run the configs stage first"
    else
        log "$n holo jobs"
        JID_HOLO=$(submit "auxt_rfaa_holo" "$ACCOUNT_GPU" "$GPU_PARTITION" \
            "$RFAA_TIME" "$RFAA_CPUS" "$RFAA_MEM" "$GPU_REQUEST --array=1-$n" \
            "bash $PIPE_ROOT/01_rfaa_modelling/rfaa_array.sbatch $PIPE_ROOT/01_rfaa_modelling/configs/joblist_holo.txt")
    fi
fi

# --------------------------------------------------------------------------- #
# analysis
# --------------------------------------------------------------------------- #
if wants analysis; then
    log "--- apo/holo analysis ---"
    dep=""
    if [[ "$CHAIN" == "1" ]]; then
        for j in "$JID_APO" "$JID_HOLO"; do
            [[ -n "$j" && "$j" != "dryrun" && "$j" != "local" ]] && dep="${dep:+$dep:}$j"
        done
    fi
    DEPEND="$dep" JID_ANALYSIS=$(DEPEND="$dep" submit "auxt_analysis" "$ACCOUNT_CPU" "$CPU_PARTITION" \
        "$ANALYSIS_TIME" "$ANALYSIS_CPUS" "$ANALYSIS_MEM" "" \
        "$(in_env "$ENV_ANALYSIS" "python $PIPE_ROOT/02_apo_holo_comparison/apo_holo_analysis.py")")
fi

# --------------------------------------------------------------------------- #
# structural homologs
# --------------------------------------------------------------------------- #
if wants homologs; then
    log "--- structural homologs ---"
    submit "auxt_homologs" "$ACCOUNT_CPU" "$CPU_PARTITION" \
        "$ANALYSIS_TIME" "$ANALYSIS_CPUS" "$ANALYSIS_MEM" "" \
        "$(in_env "$ENV_ANALYSIS" "python $PIPE_ROOT/04_structural_homologs/align_homologs.py")" >/dev/null
fi

# --------------------------------------------------------------------------- #
# pose preparation
# --------------------------------------------------------------------------- #
if wants poses; then
    log "--- pose preparation ---"
    dep=""
    [[ "$CHAIN" == "1" && -n "$JID_HOLO" && "$JID_HOLO" != "dryrun" && "$JID_HOLO" != "local" ]] && dep="$JID_HOLO"
    JID_POSES=$(DEPEND="$dep" submit "auxt_poses" "$ACCOUNT_CPU" "$CPU_PARTITION" \
        "01:00:00" "4" "16G" "" \
        "$(in_env "$ENV_RESCORE" "python $PIPE_ROOT/05_rescoring/prepare_poses.py")")
fi

# --------------------------------------------------------------------------- #
# rescoring
# --------------------------------------------------------------------------- #
if wants rescore; then
    log "--- rescoring ---"
    dep=""
    [[ "$CHAIN" == "1" && -n "$JID_POSES" && "$JID_POSES" != "dryrun" && "$JID_POSES" != "local" ]] && dep="$JID_POSES"
    DEPEND="$dep" submit "auxt_rescore" "$ACCOUNT_CPU" "$CPU_PARTITION" \
        "$RESCORE_TIME" "$RESCORE_CPUS" "$RESCORE_MEM" "" \
        "$(in_env "$ENV_RESCORE" "python $PIPE_ROOT/05_rescoring/rescore.py")" >/dev/null
fi

# --------------------------------------------------------------------------- #
# manuscript tables
# --------------------------------------------------------------------------- #
if wants tables; then
    log "--- manuscript tables ---"
    dep=""
    [[ "$CHAIN" == "1" && -n "$JID_ANALYSIS" && "$JID_ANALYSIS" != "dryrun" && "$JID_ANALYSIS" != "local" ]] && dep="$JID_ANALYSIS"
    DEPEND="$dep" submit "auxt_tables" "$ACCOUNT_CPU" "$CPU_PARTITION" \
        "00:30:00" "2" "8G" "" \
        "$(in_env "$ENV_ANALYSIS" "python $PIPE_ROOT/06_report/build_tables.py")" >/dev/null
fi

log "done"
[[ "$DRY_RUN" == "1" ]] || [[ "$LOCAL_RUN" == "1" ]] || log "watch with: squeue -u \$USER"
