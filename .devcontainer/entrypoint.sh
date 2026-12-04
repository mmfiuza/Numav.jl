#!/bin/bash

# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Adjusts devuser's UID/GID to match the host user (when HOST_UID is set by
# start-container.sh) and executes the command as devuser via gosu. Under VS
# Code, HOST_UID is 0 and VS Code remaps the UID itself.

set -e

HOST_UID=${HOST_UID:-0}
HOST_GID=${HOST_GID:-$HOST_UID}   # default GID to UID if not provided

if [ "$HOST_UID" != "0" ]; then
    changed=false
    if [ "$(id -u devuser)" != "$HOST_UID" ]; then
        usermod -u "$HOST_UID" devuser
        changed=true
    fi
    if [ "$(id -g devuser)" != "$HOST_GID" ]; then
        groupmod -g "$HOST_GID" devgroup
        changed=true
    fi
    # Fix home directory ownership only if the IDs actually changed
    if [ "$changed" = true ]; then
        chown -R "$HOST_UID:$HOST_GID" /home/devuser
    fi
    exec gosu devuser "$@"
else
    exec "$@"
fi
