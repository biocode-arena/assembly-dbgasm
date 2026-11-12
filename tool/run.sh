#!/bin/bash
# usage: run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
MAN="$1"; OUT="$2"; T="${3:-8}"
HERE="$(cd "$(dirname "$0")" && pwd)"
BIN="$HERE/bin/dbgasm"
if [ ! -x "$BIN" ]; then
  BIN="$(dirname "$OUT")/.dbgasm_bin"; g++ -O3 -std=c++17 -pthread -o "$BIN" "$HERE/src/asm.cpp"
fi
MDIR="$(cd "$(dirname "$MAN")" && pwd)"
FILES=()
while IFS=$'\t' read -r sample tech files; do
  [ "$sample" = "sample" ] && continue
  [ -z "$sample" ] && continue
  IFS=',' read -ra FS <<< "$files"
  for f in "${FS[@]}"; do case "$f" in /*) FILES+=("$f");; *) FILES+=("$MDIR/$f");; esac; done
done < "$MAN"
# choose k from input size: deeper data -> longer k
BYTES=$(du -Lcb "${FILES[@]}" | tail -1 | cut -f1)
K=${ASM_K:-}
if [ -z "$K" ]; then
  if [ "$BYTES" -gt 400000000 ]; then K=41; elif [ "$BYTES" -gt 200000000 ]; then K=35; else K=31; fi
fi
MINC=${ASM_MINC:-2}
"$BIN" "$OUT" "$T" "$K" 200 "$MINC" "${FILES[@]}"
