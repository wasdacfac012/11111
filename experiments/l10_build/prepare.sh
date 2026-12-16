#!/usr/bin/env bash
# 从仓库开一个独立的实验目录，避免重跑时覆盖归档。
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
dst="$(mktemp -d "${TMPDIR:-/tmp}/astra-l10.XXXXXXXX")"
unzip -q "$repo/handoff/Astra_L10Fast_full.zip" -d "$dst"
unzip -q "$repo/handoff/Astra_L10Fast_extra.zip" -d "$dst"
cp "$here"/*.py "$here"/l10_readable.cpp "$dst/"
cd "$dst"
sha256sum -c --quiet sources.sha256
sha256sum -c --quiet extra.sha256
(cd inputs && sha256sum -c --quiet ../inputs.sha256)
mkdir work
cp ./*.py ./*.cpp ./*.sh ./*.inc inputs.sha256 sample.in work/
ln -s ../inputs work/inputs
printf '%s\n' "$dst"
