#!/usr/bin/env bash
set -euo pipefail
cache="$HOME/.cache/stonkbot-research-ssh"
mkdir -p "$cache"
chmod 700 "$cache"
exec ssh -o BatchMode=yes -o ConnectTimeout=10 -o IPQoS=none \
 -o ControlMaster=auto -o ControlPersist=600 -o "ControlPath=$cache/%C" "$@"
