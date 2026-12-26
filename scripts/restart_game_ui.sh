#!/bin/bash
# Prepare the desktop launch, or start the server after a successful check.
set -euo pipefail

usage() {
  echo "Usage: restart_game_ui.sh stop|serve PORT" >&2
  exit 2
}

if [ "$#" -ne 2 ]; then
  usage
fi

action="$1"
port="$2"
if [ "$action" != "stop" ] && [ "$action" != "serve" ]; then
  usage
fi
if ! [[ "$port" =~ ^[0-9]+$ ]] || [ "$port" -lt 1 ] || [ "$port" -gt 65535 ]; then
  echo "The game UI port must be a number from 1 to 65535." >&2
  exit 2
fi

if [ "$port" -eq 4174 ] || [ "$port" -eq 4175 ]; then
  echo "Ports 4174 and 4175 are reserved for another program. Choose another port." >&2
  exit 2
fi

root=$(cd "$(dirname "$0")/.." && pwd)
python="$root/.venv/bin/python"
server="$root/game-ui/serve.py"
lifecycle="$root/scripts/game_ui_lifecycle.py"
if [ ! -x "$python" ] || [ ! -f "$server" ] || [ ! -f "$lifecycle" ]; then
  echo "The game UI environment is not installed in this checkout." >&2
  exit 1
fi

if [ "$action" = "stop" ]; then
  # Forward the reuse status directly to the shortcut. The detached serve
  # phase must never stop a listener that appeared after this check.
  exec "$python" -B "$lifecycle" "$port"
fi

log_dir="${XDG_STATE_HOME:-$HOME/.local/state}"
mkdir -p "$log_dir"
log="$log_dir/human-game-ui.log"
{
  echo "---- $(date -u +%Y-%m-%dT%H:%M:%SZ) port ${port} ----"
} >> "$log"
cd "$root"
exec "$python" -B game-ui/serve.py --port "$port" >> "$log" 2>&1
