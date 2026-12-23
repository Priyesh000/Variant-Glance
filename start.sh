#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh scripts/model.sh
[ -n "${VG_FILES:-}" ] || mkdir -p files
docker compose up -d --build --wait
echo 'Open http://127.0.0.1:8731'
