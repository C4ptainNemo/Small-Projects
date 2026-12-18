#!/bin/bash
#
# can_tmux.sh - open a tmux session with several windows running CAN tools
#
# Usage:
#   ./can_tmux.sh              # uses vcan0 (virtual CAN, no hardware needed)
#   ./can_tmux.sh can0         # uses a real CAN interface
#   ./can_tmux.sh can0 250000  # real interface at a different bitrate
#
# Requires: tmux, can-utils   (sudo apt install tmux can-utils)
#
# Inside tmux:
#   Ctrl+b then n / p   next / previous window
#   Ctrl+b then 0-9     jump to a window
#   Ctrl+b then arrow   move between panes in a window
#   Ctrl+b then z       zoom the current pane to full size (again to undo)
#   Ctrl+b then d       detach (everything keeps running)
#   tmux attach -t can  re-attach later
#   tmux kill-session -t can   stop everything

set -e

SESSION="can"
IFACE="${1:-vcan0}"
BITRATE="${2:-250000}"

# ---------------------------------------------------------------------------
# Windows to open: "window-name|command"
# Edit, add or remove lines here to change what runs.
#
# Several commands in one window:
#   - One after another:  use && or ;   e.g. "setup|cmd1 && cmd2 && cmd3"
#       && runs the next command only if the previous one succeeded
#       ;  runs the next command no matter what
#   - Side by side:       use ;;        e.g. "gens|cmd1 ;; cmd2 ;; cmd3"
#       each command gets its own pane in the window, all running at once
# ---------------------------------------------------------------------------
#
# One window, four panes (2x2 grid):
#   top-left: monitor      top-right: fixed ID 0x123
#   bottom-left: random    bottom-right: incrementing data on ID 0x200
# Change any of the four commands below to suit.
PANE1="candump -tz $IFACE"
PANE2="cangen $IFACE -g 100 -I 123 -L 8 -D r -v"
PANE3="cangen $IFACE -g 50 -I r -L r -D r -v"
PANE4="cangen $IFACE -g 200 -I 200 -L 8 -D i -v"

WINDOWS=(
    "can|$PANE1 ;; $PANE2 ;; $PANE3 ;; $PANE4"
)

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
for cmd in tmux cangen candump; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "Error: '$cmd' not found. Install with: sudo apt install tmux can-utils"
        exit 1
    fi
done

# If the session is already running, just attach to it
if tmux has-session -t "$SESSION" 2>/dev/null; then
    echo "Session '$SESSION' already exists, attaching..."
    exec tmux attach -t "$SESSION"
fi

# ---------------------------------------------------------------------------
# Set up the CAN interface
# ---------------------------------------------------------------------------
if [[ "$IFACE" == vcan* ]]; then
    # Virtual CAN: create it if it doesn't exist
    if ! ip link show "$IFACE" >/dev/null 2>&1; then
        echo "Creating virtual CAN interface $IFACE (needs sudo)..."
        sudo modprobe vcan
        sudo ip link add dev "$IFACE" type vcan
    fi
    sudo ip link set up "$IFACE"
else
    # Real CAN: make sure it exists, then bring it up with the bitrate
    if ! ip link show "$IFACE" >/dev/null 2>&1; then
        echo "Error: interface $IFACE not found. Is the CAN adapter plugged in?"
        exit 1
    fi
    if ! ip link show "$IFACE" | grep -q "state UP\|UP,"; then
        echo "Bringing up $IFACE at $BITRATE bit/s (needs sudo)..."
        sudo ip link set "$IFACE" type can bitrate "$BITRATE"
        sudo ip link set up "$IFACE"
    fi
fi

# ---------------------------------------------------------------------------
# Create the tmux session and windows
# ---------------------------------------------------------------------------
first=true
for entry in "${WINDOWS[@]}"; do
    name="${entry%%|*}"
    rest="${entry#*|}"

    # Split the command part on ";;" - each piece becomes its own pane
    panes=()
    while [[ "$rest" == *";;"* ]]; do
        panes+=("${rest%%;;*}")
        rest="${rest#*;;}"
    done
    panes+=("$rest")

    if $first; then
        tmux new-session -d -s "$SESSION" -n "$name"
        first=false
    else
        tmux new-window -t "$SESSION" -n "$name"
    fi

    for i in "${!panes[@]}"; do
        read -r pane_cmd <<< "${panes[$i]}"   # trim surrounding spaces

        if (( i > 0 )); then
            tmux split-window -t "$SESSION:$name"
            tmux select-layout -t "$SESSION:$name" tiled
        fi

        # send-keys types the command into the pane's shell, so after you
        # stop it with Ctrl+C you still have a shell there to re-run or edit it
        tmux send-keys -t "$SESSION:$name" "$pane_cmd" C-m
    done
done

# Start on the first window, with the monitor pane selected
tmux select-window -t "$SESSION:${WINDOWS[0]%%|*}"
tmux select-pane -t "$SESSION:${WINDOWS[0]%%|*}.{top-left}"
exec tmux attach -t "$SESSION"
