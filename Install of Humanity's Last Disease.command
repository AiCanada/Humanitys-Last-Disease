#!/bin/bash
# Keep this compatible with the Bash 3.2 supplied by macOS.
set -euo pipefail

usage() {
    cat <<'HELP'
Usage: bash "Install of Humanity's Last Disease.command" [--upgrade] [--dry-run] [--skip-shortcut]
       bash "Install of Humanity's Last Disease.command" --check | --rollback | --launch

Install the Game UI on macOS for Apple silicon or Intel.
  --upgrade        Update packages separately and switch after validation.
  --check          Check the active installation offline without changing it.
  --rollback       Switch back to the previous verified package environment.
  --dry-run        Preview the install without downloading or writing files.
  --skip-shortcut  Leave the Desktop unchanged.
  --launch         Open the installed Game UI without running setup.
  -h, --help       Show these options.

This installs the desktop interface, file viewer and PDF tools.
The Linux CUDA runtime and local generation are unavailable on macOS.
HELP
}

fail() { printf '%s\n' "$1" >&2; exit 1; }

action=install
preview=false
shortcut=true
for arg in "$@"; do
    case "$arg" in
        --dry-run) preview=true ;;
        --skip-shortcut) shortcut=false ;;
        --upgrade|--check|--rollback|--launch)
            if [[ "$action" != install ]]; then
                echo "Choose one installer action." >&2
                exit 2
            fi
            action="${arg#--}" ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $arg" >&2; usage >&2; exit 2 ;;
    esac
done
if [[ "$action" != install && "$action" != upgrade && $# != 1 ]]; then
    echo "Use --$action on its own." >&2
    exit 2
fi

# Follow both relative and absolute links without relying on GNU readlink -f.
source_file="${BASH_SOURCE[0]}"
links=0
while [[ -L "$source_file" ]]; do
    links=$((links + 1))
    [[ "$links" -le 40 ]] || fail "Too many links to the installer."
    link="$(readlink "$source_file")"
    [[ "$link" == /* ]] || link="$(dirname "$source_file")/$link"
    source_file="$link"
done
root="$(CDPATH= cd -P -- "$(dirname "$source_file")" && pwd)"
cd "$root"
requirements="scripts/requirements-macos.txt"
checks="scripts/installer_environment.py"
for file in .project-root "$requirements" "$checks" src/rfproteina/__init__.py game-ui/serve.py game-ui/index.html configs/inference.yaml; do
    [[ -f "$file" ]] || fail "Missing $file. Extract the complete project folder and try again."
done

[[ "$(uname -s)" == Darwin ]] || fail "This installer requires macOS. See README.md for Windows and Linux."
# A translated Terminal and a shortcut opened from Finder must use the same environment.
machine="$(uname -m)"
if [[ "$machine" == x86_64 && "$(sysctl -n sysctl.proc_translated 2>/dev/null || true)" == 1 ]]; then
    machine=arm64
fi
# SHA-256 of each official astral-sh/uv archive and the uv executable inside.
version=0.13.4
case "$machine" in
    arm64)
        arch=aarch64
        checksum=e0b1d4743ce64c55d9f0f4a444afa6b81125680070ee04e853fcd0f6c1ebf8f1
        binary_sha=cd510bf93fddcbf0799eb0b7bd9aae87e850a5596aeb4594c12aba72fd4e388b ;;
    x86_64)
        arch=x86_64
        checksum=7be2dcd316122f4b3e5a0a7889f6248266c14425374e105ff7dc9779184603a6
        binary_sha=fefe521430a02cc6a2e07da9b870b9a516d7fa42e6586d8bf5dcfb85b6bcaf39 ;;
    *) fail "This installer supports Apple silicon and Intel Macs." ;;
esac

state="$root/.human-macos/$arch"
active_file="$state/active"
uv="$state/uv-$version"
umask 077
for path in "$root/.human-macos" "$state" "$state/python" "$uv" "$active_file"; do
    [[ ! -L "$path" ]] || fail "Setup cannot use a symbolic link at $path. Use a local project folder."
done

# Serialize writers before reading the active selection. Launch and preview never take the lock.
lock="$state/.setup-lock"
cleanup() {
    rm -f "$lock/archive" "$lock/uv" "$lock/active" "$lock/pid"
    rmdir "$lock"
}
if [[ "$preview" == false && "$action" != launch && "$action" != check ]]; then
    if [[ "$action" == rollback && ! -d "$state" ]]; then
        fail "No previous verified environment is available."
    fi
    mkdir -p "$state"
    mkdir "$lock" 2>/dev/null || fail "Cannot start setup. Check for another installer or a leftover lock at $lock."
    trap cleanup EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM HUP
    printf '%s\n' "$$" > "$lock/pid"
fi

# Virtual environments embed absolute paths. Rotate three fixed folders so a
# failed upgrade leaves both the running version and its rollback copy intact.
active=venv
previous=none
is_slot() { [[ "$1" == venv || "$1" == venv-2 || "$1" == venv-3 ]]; }
if [[ -e "$active_file" ]]; then
    [[ -f "$active_file" ]] || fail "Invalid installation selection at $active_file."
    selection="$(<"$active_file")"
    active="${selection%% *}"
    previous="${selection#* }"
    if ! is_slot "$active" || [[ "$previous" == "$active" ]] ||
            { [[ "$previous" != none ]] && ! is_slot "$previous"; }; then
        fail "Invalid installation selection at $active_file."
    fi
fi
selected="$active"
if [[ "$action" == upgrade ]]; then
    for candidate in venv venv-2 venv-3; do
        if [[ "$candidate" != "$active" && "$candidate" != "$previous" ]]; then
            selected="$candidate"
            break
        fi
    done
elif [[ "$action" == rollback ]]; then
    [[ "$previous" != none ]] || fail "No previous verified environment is available."
    selected="$previous"
fi
venv="$state/$selected"
python="$venv/bin/python"
ready="$venv/.human-ready"
# The interpreter itself is normally a link to the managed Python installation.
for path in "$venv" "$venv/bin" \
            "$venv/lib" "$venv/lib/python3.12" "$venv/lib/python3.12/site-packages" \
            "$venv/pyvenv.cfg" "$ready"; do
    [[ ! -L "$path" ]] || fail "Setup cannot use a symbolic link at $path. Use a local project folder."
done
export PYTHONPATH="$root/src" PYTHONNOUSERSITE=1
unset PYTHONHOME __PYVENV_LAUNCHER__ VIRTUAL_ENV UV_PROJECT_ENVIRONMENT UV_SYSTEM_PYTHON
if [[ "$action" == launch || "$action" == check || "$action" == rollback ]]; then
    [[ -f "$ready" && -x "$python" && -f "$venv/pyvenv.cfg" ]] ||
        fail "Setup is incomplete. Run the macOS installer with --upgrade to prepare a separate environment."
fi
if [[ "$action" == launch ]]; then
    echo "Keep this window open while using the Game UI. Press Control-C to stop."
    exec "$python" -B game-ui/serve.py --open-browser
fi

echo "macOS Game UI ($arch). Local CUDA generation is unavailable on macOS."
if [[ "$arch" == x86_64 ]]; then
    echo "The optional RDKit package is unavailable for Intel Macs at the required version."
fi
if [[ "$preview" == true ]]; then
    echo "Would prepare Python 3.12 in $venv and install $requirements."
    if [[ "$action" == upgrade ]]; then
        echo "Would keep $active active until the new environment passes all checks."
    fi
    if [[ "$shortcut" == true ]]; then
        echo "Would add Human.command to the Desktop if the name is available."
    fi
    echo "Preview complete. No changes made."
    exit 0
fi

matches_sha() {
    local digest
    digest="$(shasum -a 256 < "$1")" || return 1
    [[ "${digest%% *}" == "$2" ]]
}
if [[ -e "$uv" && ! -f "$uv" ]]; then
    fail "Expected an installer file at $uv."
fi
if [[ ! -x "$uv" ]] || ! matches_sha "$uv" "$binary_sha"; then
    if [[ "$action" == check || "$action" == rollback ]]; then
        fail "The verified copy of uv is missing or damaged. Run the installer to restore it."
    fi
    target="uv-$arch-apple-darwin"
    echo "Downloading uv $version and checking its SHA-256 checksum..."
    curl -q -fLsS --retry 2 --connect-timeout 20 --max-time 300 --proto '=https' --proto-redir '=https' -o "$lock/archive" \
        "https://github.com/astral-sh/uv/releases/download/$version/$target.tar.gz"
    matches_sha "$lock/archive" "$checksum" || fail "Download checksum mismatch. Setup stopped."
    tar -xOzf "$lock/archive" "$target/uv" > "$lock/uv"
    matches_sha "$lock/uv" "$binary_sha" || fail "Executable checksum mismatch. Setup stopped."
    chmod 700 "$lock/uv"
    mv "$lock/uv" "$uv"
fi

# Keep Python local to this checkout, even with another virtual environment active.
export UV_PYTHON_INSTALL_DIR="$state/python"
if [[ "$action" == install || "$action" == upgrade ]]; then
    reused=false
    # Only a previously verified inactive slot may be reused during upgrade.
    # Its package manager installs just the changed dependencies. If the
    # fingerprint differs, build an independent environment as on first setup.
    if [[ "$action" == upgrade && -f "$ready" && -x "$python" && -f "$venv/pyvenv.cfg" ]] &&
            "$python" -I -B "$checks" reuse-macos "$venv"; then
        reused=true
    fi
    rm -f "$ready"
    if [[ "$action" == upgrade && "$reused" == false && -d "$venv" ]]; then
        rm -rf -- "$venv"
    fi
    if [[ ! -x "$python" || ! -f "$venv/pyvenv.cfg" ]]; then
        "$uv" --no-config venv --no-project --managed-python --python 3.12 --allow-existing "$venv"
    fi
    if [[ "$reused" == false ]]; then
        "$python" -I -B "$checks" verify "$venv"
    fi
    # APFS clones (or uv's copy fallback) have independent mutable contents.
    packages=(--python "$python" --link-mode clone --only-binary :all: -r "$requirements")
    if [[ "$action" == upgrade ]]; then
        echo "Updating packages in $selected. Keeping $active active during the checks."
        packages+=(--upgrade)
    fi
    "$uv" --no-config pip install "${packages[@]}"
    "$python" -I -B "$checks" check "$venv" "$uv" macos "$action"
else
    "$python" -I -B "$checks" check "$venv" "$uv" macos
fi
if [[ "$action" == check ]]; then
    echo "Game UI checks passed for $selected."
    exit 0
fi
if [[ "$action" != rollback ]]; then
    : > "$ready"
fi
if [[ "$selected" != "$active" ]]; then
    if [[ -f "$state/$active/.human-ready" ]]; then previous="$active"; fi
    if [[ "$previous" == "$selected" ]]; then previous=none; fi
    printf '%s %s\n' "$selected" "$previous" > "$lock/active"
    mv -f "$lock/active" "$active_file"
    echo "Activated the verified $selected environment."
fi
if [[ "$action" == rollback ]]; then
    echo "Rollback complete. Reopen the Game UI to use the restored environment."
    exit 0
fi

echo "The Game UI is ready. To open it from this folder, run"
echo "  bash \"Install of Humanity's Last Disease.command\" --launch"
if [[ "$shortcut" == true ]]; then
    icon="$HOME/Desktop/Human.command"
    printf -v command '#!/bin/bash\nexec /bin/bash %q --launch\n' "$root/${source_file##*/}"
    if [[ -L "$icon" || -e "$icon" ]]; then
        if [[ ! -L "$icon" && -f "$icon" && -x "$icon" ]] && printf '%s' "$command" | cmp -s - "$icon"; then
            echo "Your Human.command desktop shortcut is up to date."
        else
            echo "Left the existing Desktop/Human.command untouched."
        fi
    elif (set -C; printf '%s' "$command" > "$icon") && chmod 700 "$icon"; then
        echo "Double-click Human.command on your desktop to open the Game UI."
    else
        echo "Could not add the desktop shortcut. Use the launch command above." >&2
    fi
fi
