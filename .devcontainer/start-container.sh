#!/bin/bash

# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Starts the dev container from a terminal and opens a bash shell in it. If the
# container is already running (for example, started by VS Code), it just
# opens a shell in it. Makes sure an ssh-agent runs at a fixed path shared
# with the container, and adds SSH keys from a given directory (or ~/.ssh) to
# it, so git over SSH works inside.
#
# Usage: ./.devcontainer/start-container.sh [path-to-ssh-keys]

set -e

# Move to the script's directory (.devcontainer/)
cd "$(dirname "$0")"

# Directory of the agent socket, mounted at /ssh-agent by docker-compose.yml
AGENT_DIR="$HOME/.cache/numav/ssh-agent"

# Start an ssh-agent at $AGENT_DIR/agent.sock, unless one already runs there.
# The path never changes, so the container keeps working across restarts.
start_ssh_agent() {
    mkdir -p "$AGENT_DIR"
    export SSH_AUTH_SOCK="$AGENT_DIR/agent.sock"
    # ssh-add -l exits with 2 when it cannot reach an agent
    local status=0
    ssh-add -l >/dev/null 2>&1 || status=$?
    if [ "$status" -eq 2 ]; then
        rm -f "$SSH_AUTH_SOCK"
        ssh-agent -a "$SSH_AUTH_SOCK" >/dev/null
    fi
}

# Add all private keys from a directory to ssh-agent
add_ssh_keys() {
    local key_dir="${1:-$HOME/.ssh}"  # Default to ~/.ssh if no argument

    if [ ! -d "$key_dir" ]; then
        echo "Warning: directory $key_dir does not exist, no SSH keys added" >&2
        return 0
    fi

    for key in "$key_dir"/*; do
        [ -f "$key" ] || continue

        # Skip files that are definitely not private keys
        if [[ "$key" == *.pub ]] || \
           [[ "$key" == *known_hosts* ]] || \
           [[ "$key" == *authorized_keys* ]] || \
           [[ "$key" == *config* ]]; then
            continue
        fi

        # Skip if file is world-readable (private keys should be protected)
        if [ "$(stat -c %a "$key" | cut -c 3)" -ge 4 ]; then
            echo "Warning: skipping $key - file is world-readable" >&2
            continue
        fi

        if ssh-add "$key" 2>/dev/null; then
            echo "Added ssh key: $(basename "$key")"
        else
            echo "Skipped: $(basename "$key")" \
                "(not a valid private key or requires passphrase)"
        fi
    done
}

HOST_UID=$(id -u)
HOST_GID=$(id -g)
export HOST_UID HOST_GID

start_ssh_agent
add_ssh_keys "$1"

if [ -z "$(docker compose ps --status running -q numav)" ]; then
    docker compose up -d --build
    # Wait until the entrypoint has remapped devuser to the host UID
    for _ in $(seq 60); do
        if docker compose exec -T numav id -u devuser 2>/dev/null \
            | grep -qx "$HOST_UID"; then
            break
        fi
        sleep 0.5
    done
fi

# Copy the host's git configuration, like VS Code does
if [ -f "$HOME/.gitconfig" ]; then
    docker compose cp "$HOME/.gitconfig" numav:/home/devuser/.gitconfig
    docker compose exec -T -u 0 numav \
        chown devuser:devgroup /home/devuser/.gitconfig
fi

exec docker compose exec -u devuser numav bash
