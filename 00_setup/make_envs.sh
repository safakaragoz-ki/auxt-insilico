#!/usr/bin/env bash
# =============================================================================
#  00_setup/make_envs.sh - build the conda environments on Arrhenius.
#
#  Nothing is installed by hand: Arrhenius provides conda as a module, in two
#  flavours, and they are not interchangeable.
#
#      Miniforge3/...        x86-64   login and CPU nodes
#      GPU/Miniforge3/...    aarch64  GH200 GPU nodes  (only visible there)
#
#  An environment built with one will not run under the other. So:
#
#      # on the login node (x86-64)
#      bash 00_setup/make_envs.sh analysis
#      bash 00_setup/make_envs.sh rescore
#
#      # on a GPU node (aarch64), only if you need RFAA from this pipeline
#      interactive -A <project>-gpu --partition gpu --gpus 1
#      bash 00_setup/make_envs.sh rfaa
#
#  `check` reports what exists and what architecture it was built for, and
#  installs nothing. Start there.
#
#  This script never prompts, so it is safe to paste a block of these lines.
# =============================================================================
set -euo pipefail

PIPE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck source=/dev/null
source "$PIPE_ROOT/00_setup/cluster.conf"

TARGET="${1:-check}"
ARCH="$(uname -m)"

say()  { printf '>>> %s\n' "$*"; }
warn() { printf '!!! %s\n' "$*" >&2; }
die()  { printf '!!! %s\n' "$*" >&2; exit 1; }

load_conda() {
    if ! command -v module >/dev/null 2>&1; then
        # shellcheck source=/dev/null
        [[ -f /etc/profile.d/lmod.sh ]] && source /etc/profile.d/lmod.sh
        # shellcheck source=/dev/null
        [[ -f /etc/profile.d/modules.sh ]] && source /etc/profile.d/modules.sh
    fi
    command -v module >/dev/null 2>&1 || die "no 'module' command on $(hostname)"

    say "loading $CONDA_MODULE  (arch $ARCH, node $(hostname))"
    module load "$CONDA_MODULE" 2>/dev/null || {
        warn "could not load $CONDA_MODULE"
        warn "modules matching Miniforge here:"
        module avail 2>&1 | grep -i miniforge >&2 || true
        [[ "$ARCH" != "aarch64" ]] && warn "the GPU/ modules only appear on a GPU node"
        die "fix CONDA_MODULE_CPU / CONDA_MODULE_GPU in 00_setup/cluster.conf"
    }
    command -v conda >/dev/null 2>&1 || die "no conda after loading $CONDA_MODULE"
    eval "$(conda shell.bash hook)"
    export PYTHONNOUSERSITE=1

    # Reuse the existing package cache if it is there. Saves a large download
    # for the PyMOL stack, and is harmless when it holds nothing relevant.
    if [[ -d "$CONDA_PKGS_DIRS" ]]; then
        export CONDA_PKGS_DIRS
        say "package cache: $CONDA_PKGS_DIRS ($(du -sh "$CONDA_PKGS_DIRS" 2>/dev/null | cut -f1))"
    else
        warn "no package cache at $CONDA_PKGS_DIRS; everything will be downloaded"
    fi

    SOLVER="$CONDA_CMD"
    command -v "$SOLVER" >/dev/null 2>&1 || { warn "$SOLVER not found, using conda"; SOLVER=conda; }
}

env_arch() {
    # Report the architecture an existing env was built for, by asking its python.
    local prefix="$1"
    [[ -x "$prefix/bin/python" ]] || { echo "no-python"; return; }
    "$prefix/bin/python" -c 'import platform; print(platform.machine())' 2>/dev/null || echo "will-not-run-here"
}

do_check() {
    say "architecture of this node: $ARCH ($(hostname))"
    say "env prefix directory     : $ENV_PREFIX_DIR"
    echo
    printf '%-12s %-10s %-52s %s\n' "env" "built for" "prefix" "state"
    for name in "$ENV_ANALYSIS" "$ENV_RESCORE" "$ENV_RFAA"; do
        local prefix="$ENV_PREFIX_DIR/$name"
        if [[ -d "$prefix" ]]; then
            local a; a="$(env_arch "$prefix")"
            local state="ok"
            [[ "$a" == "will-not-run-here" ]] && state="built for the OTHER architecture"
            [[ "$a" == "no-python" ]]         && state="incomplete, no python"
            [[ "$a" != "$ARCH" && "$a" != "will-not-run-here" && "$a" != "no-python" ]] \
                && state="built for $a, not $ARCH"
            printf '%-12s %-10s %-52s %s\n' "$name" "$a" "$prefix" "$state"
        else
            printf '%-12s %-10s %-52s %s\n' "$name" "-" "$prefix" "not built"
        fi
    done
    echo
    say "RFAA checkout: $([[ -d "$RFAA_HOME" ]] && echo "$RFAA_HOME" || echo "MISSING ($RFAA_HOME)")"
    if [[ -d "$PIPE_ROOT/arrhenius" ]]; then
        echo
        warn "this repository also contains arrhenius/, a separate RFAA setup."
        warn "if that one already works, use it for stage 01 rather than the"
        warn "'rfaa' env here, and point RFAA_OUTPUT_DIR at its output."
    fi
}

# --- analysis env: geometry, tables, figures, PyMOL --------------------------
# numpy does the superpositions (exact Kabsch); PyMOL is needed only for the
# legacy all-atom `align` values and the .pse session files. x86-64: both
# pymol-open-source and the cached package set are linux-64.
make_analysis() {
    [[ "$ARCH" == "x86_64" ]] || die "build this on the login node (x86-64), not on $ARCH"
    load_conda
    say "building $ENV_PREFIX_DIR/$ENV_ANALYSIS"
    "$SOLVER" create -y -p "$ENV_PREFIX_DIR/$ENV_ANALYSIS" -c conda-forge \
        python=3.11 numpy pandas scipy matplotlib seaborn \
        pymol-open-source rdkit biopython pyyaml
    say "checking it"
    "$ENV_PREFIX_DIR/$ENV_ANALYSIS/bin/python" - <<'PY'
import numpy, pandas, scipy, platform
print(f"  numpy {numpy.__version__}, pandas {pandas.__version__}, scipy {scipy.__version__} on {platform.machine()}")
try:
    from pymol import cmd
    print("  pymol: ok")
except Exception as e:
    print(f"  pymol: NOT importable ({e}) - stages 02 and 04 still run, without the align values and .pse files")
PY
    say "analysis env done"
}

# --- rescoring env: smina + openbabel + rdkit --------------------------------
# conda-forge ships smina for x86-64 only, so this is a CPU-node env.
make_rescore() {
    [[ "$ARCH" == "x86_64" ]] || die "smina is x86-64 only; build this on the login node, not on $ARCH"
    load_conda
    say "building $ENV_PREFIX_DIR/$ENV_RESCORE"
    "$SOLVER" create -y -p "$ENV_PREFIX_DIR/$ENV_RESCORE" -c conda-forge \
        python=3.11 numpy pandas rdkit openbabel smina
    say "checking it"
    if [[ -x "$ENV_PREFIX_DIR/$ENV_RESCORE/bin/smina" ]]; then
        say "smina: $("$ENV_PREFIX_DIR/$ENV_RESCORE/bin/smina" --version 2>&1 | head -1)"
    else
        warn "smina did not install. Stage 05 pose preparation still works; scoring needs"
        warn "smina or gnina on PATH. A static build from https://sourceforge.net/projects/smina/"
        warn "dropped in $ENV_PREFIX_DIR/$ENV_RESCORE/bin/ also works."
    fi
    say "rescoring env done"
}

# --- RFAA env ----------------------------------------------------------------
make_rfaa() {
    [[ "$ARCH" == "aarch64" ]] || die "build this on a GPU node (aarch64), not on $ARCH:
    interactive -A $ACCOUNT_GPU --partition $GPU_PARTITION --gpus 1"
    [[ -d "$RFAA_HOME" ]] || die "no RFAA checkout at $RFAA_HOME
    git clone https://github.com/baker-laboratory/RoseTTAFold-All-Atom \"$RFAA_HOME\"
    then fetch the weights as its README describes."
    load_conda

    say "building $ENV_PREFIX_DIR/$ENV_RFAA"
    local envfile="$RFAA_HOME/environment.yaml"
    if [[ -f "$envfile" ]]; then
        say "using the checkout's own $envfile"
        "$SOLVER" env create -y -p "$ENV_PREFIX_DIR/$ENV_RFAA" -f "$envfile" || {
            warn "the checkout's environment.yaml did not solve on aarch64."
            warn "This is expected: it pins x86 CUDA builds. Build a bare env and"
            warn "install torch from the aarch64 CUDA index instead:"
            warn "  $SOLVER create -y -p $ENV_PREFIX_DIR/$ENV_RFAA -c conda-forge python=3.10 pip ninja cmake"
            warn "  conda activate $ENV_PREFIX_DIR/$ENV_RFAA"
            warn "  pip install --index-url https://download.pytorch.org/whl/cu124 torch"
            exit 1
        }
    else
        "$SOLVER" create -y -p "$ENV_PREFIX_DIR/$ENV_RFAA" -c conda-forge \
            python=3.10 pip ninja cmake
    fi

    conda activate "$ENV_PREFIX_DIR/$ENV_RFAA"
    say "checking torch and the GPU"
    python - <<'PY' || true
try:
    import torch
    print(f"  torch {torch.__version__}, cuda {torch.version.cuda}, available {torch.cuda.is_available()}")
    if torch.cuda.is_available():
        print(f"  device: {torch.cuda.get_device_name(0)}")
except ImportError:
    print("  torch not installed yet")
PY
    cat <<EOF

>>> remaining steps, if torch is missing or CUDA is unavailable:
      pip install --index-url https://download.pytorch.org/whl/cu124 torch
>>> then install RFAA and its SE3 kernels:
      cd $RFAA_HOME && pip install -e .
      cd rf2aa/SE3Transformer && pip install --no-cache-dir -r requirements.txt && python setup.py install
EOF
}

case "$TARGET" in
    check)    do_check ;;
    analysis) make_analysis ;;
    rescore)  make_rescore ;;
    rfaa)     make_rfaa ;;
    *) echo "usage: $0 [check|analysis|rescore|rfaa]" >&2; exit 2 ;;
esac
