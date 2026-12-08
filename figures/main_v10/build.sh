#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build out
[ "$#" -gt 0 ] || set -- 1 2 3 4 5 6
for n in "$@"; do
  "${LIVER_MR_PYTHON:-python3}" -B "fig$n.py"
  node render_scene.mjs "out/Fig$n.pptx" "build/fig$n.json"
  "${LIVER_MR_PYTHON:-python3}" -B fix_pptx.py "out/Fig$n.pptx"
done
