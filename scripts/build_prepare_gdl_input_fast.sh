#!/usr/bin/env bash
# Build scripts/bin/prepare_gdl_input_fast, the C drop-in for scripts/prepare_gdl_input.py.
# A static binary is tried first (it then also runs on machines with an older glibc);
# without a static libc the binary is linked dynamically. Not tracked in git (see .gitignore).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CC=${CC:-gcc}
mkdir -p "$HERE/bin"
SRC="$HERE/prepare_gdl_input_fast.c"
OUT="$HERE/bin/prepare_gdl_input_fast"
FLAGS=(-O3 -Wall -Wextra -pthread)
if "$CC" "${FLAGS[@]}" -static -o "$OUT.tmp" "$SRC" 2>/dev/null; then
  echo "built (static): $OUT"
else
  "$CC" "${FLAGS[@]}" -o "$OUT.tmp" "$SRC"
  echo "built (dynamic): $OUT"
fi
mv "$OUT.tmp" "$OUT"
