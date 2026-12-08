#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build out
[ "$#" -gt 0 ] || set -- 1 2 3
for n in "$@"; do
  "${LIVER_MR_PYTHON:-python3}" -B "figS$n.py"
  node render_scene.mjs "out/FigS$n.pptx" "build/figS$n.json"
  "${LIVER_MR_PYTHON:-python3}" -B fix_pptx.py "out/FigS$n.pptx"
done
