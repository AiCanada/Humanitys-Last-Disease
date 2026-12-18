#!/usr/bin/env bash
# Install the native model runtime or development tools.

set -e

repo_root="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$repo_root"

# Install the same project profile into either the original environment or
# the installer's isolated copy. Never rely on an inherited VIRTUAL_ENV.
install_project_packages() {
    local env_dir="$1" build_torch_constraint
    shift
    build_torch_constraint=$("$env_dir/bin/python" -B -c "import tomllib; print(next(d for d in tomllib.load(open('pyproject.toml', 'rb'))['project']['dependencies'] if d.startswith('torch')))")
    "$env_dir/bin/uv" pip install --python "$env_dir/bin/python" --build-constraint <(printf '%s\n' "$build_torch_constraint") --torch-backend cu132 -e ".[all-cuda13]" "$@"
}

# Internal handoff from maintain_human.py. Skip all first-install side effects.
if [[ "${1:-}" == --staged-upgrade ]]; then
    [[ "${2:-}" == "$repo_root"/.human-linux/slot-[123]/venv && -f "$2/pyvenv.cfg" ]] || exit 2
    [[ "$(CDPATH= cd -P -- "$2" && pwd)" == "$2" && ! "$2" -ef "$repo_root/.venv" ]] || exit 2
    # uv may hard-link or symlink cached packages by default. A staged upgrade
    # needs independent files even when the active environment used that cache.
    install_project_packages "$2" --upgrade --link-mode copy
    exit 0
fi

runtime=false
case "${1:-}" in
    --runtime) runtime=true ;;
    "") ;;
    *) echo "Usage: bash scripts/setup_venv.sh [--runtime]" >&2; exit 2 ;;
esac
if [[ "$runtime" == true && ( "$(uname -s)" != Linux || "$(uname -m)" != x86_64 ) ]]; then
    echo "The native CUDA 13 dependency profile currently supports Linux x86_64 only." >&2
    exit 1
fi

# ── 1. Install uv ──────────────────────────────────────────────────────────
if ! command -v uv &>/dev/null; then
    echo ">>> Installing uv..."
    curl -LsSf https://astral.sh/uv/install.sh | UV_NO_MODIFY_PATH=1 sh
    # Add uv to PATH for the remainder of this script
    source "$HOME/.local/bin/env"
else
    echo ">>> uv already installed: $(uv --version)"
fi

# ── 3. Create virtualenv ───────────────────────────────────────────────────
if [ ! -d ".venv" ]; then
    echo ">>> Creating .venv with Python (>=3.12,<=3.12.10)..."
    uv python install '>=3.12,<=3.12.10'
    uv venv --python '>=3.12,<=3.12.10'
else
    echo ">>> .venv already exists — skipping creation."
fi

source .venv/bin/activate

# Keep CUDA backend support independent of an older uv on the host.
uv pip install "uv==0.13.4"
runtime_uv="$repo_root/.venv/bin/uv"


# ── 5. Custom metrics scaffolding ──────────────────────────────────────────
CUSTOM_METRICS_CONFIG="configs/metrics/custom_metrics/all_custom_metrics.yaml"
if [ ! -f "$CUSTOM_METRICS_CONFIG" ]; then
    mkdir -p "$(dirname "$CUSTOM_METRICS_CONFIG")"
    cat > "$CUSTOM_METRICS_CONFIG" << 'EOF'
# @package metrics
#
# Git-ignored: register your own custom metrics here without touching tracked
# files. See docs/how-to/advanced/custom-metrics.md for the full guide.
#
# inline_metrics:
#   my_metric:
#     _target_: rfproteina.metrics.custom_metrics.my_module.MyMetric
#
# refolding_metrics:
#   my_refolding_metric:
#     _target_: rfproteina.metrics.custom_metrics.my_module.MyRefoldingMetric
EOF
    echo ">>> Created custom metrics config at $CUSTOM_METRICS_CONFIG."
else
    echo ">>> $CUSTOM_METRICS_CONFIG already exists — skipping."
fi

# Create the (git-ignored) Python package dir so it's ready for custom metric modules.
CUSTOM_METRICS_PKG="src/rfproteina/metrics/custom_metrics"
mkdir -p "$CUSTOM_METRICS_PKG"

# Same for custom sampling transforms. See docs/how-to/run-the-model.md#sampling-transforms.
CUSTOM_SAMPLING_TRANSFORMS_PKG="src/rfproteina/transforms/sampling"
mkdir -p "$CUSTOM_SAMPLING_TRANSFORMS_PKG"

# ── 6. Install dependencies ────────────────────────────────────────────────
echo ">>> Installing dependencies..."
if [[ "$runtime" == true ]]; then
    install_project_packages "$repo_root/.venv"
    "$runtime_uv" pip check
    echo ">>> Native CUDA 13 environment ready: source $repo_root/.venv/bin/activate"
    exit 0
fi
install_project_packages "$repo_root/.venv" --group dev
"$runtime_uv" pip check

# ── Register Jupyter kernel (non-fatal) ──────────────────────────────────────
echo ">>> Registering Jupyter kernel..."
if python -m ipykernel install --user --name rfd4-proteina --display-name "RFD4-Proteina (.venv)"; then
    echo ">>> Registered kernel \"RFD4-Proteina (.venv)\" — pick it from Jupyter's kernel picker."
else
    echo ">>> WARNING: could not register the Jupyter kernel automatically. Register it manually:"
    echo "    python -m ipykernel install --user --name rfd4-proteina --display-name \"RFD4-Proteina (.venv)\""
fi

echo ">>> Development environment ready: source $repo_root/.venv/bin/activate"
