#!/usr/bin/env bash
# build.sh - build the patched ssearch36 that sear uses when it exists (tools/fasta36_simd/bin/ssearch36).
#
# The patch (sw_fwd_simd.diff, against FASTA36 tag fasta-v36.3.8g, the version in the sinederella conda env) replaces
# the scalar forward pass in sw_walign() with an exact SSE2 version that returns the same score and the same end cell.
# In sear about 90 % of ssearch36's time is that pass; sear on hedgehog chromosome NC_080169.1 went from 344 s to 156 s
# with byte-identical output (docs/WINDOW_SIZE.md, "Faster ssearch36"). x86-64 only (SSE2). FASTA36 is Apache-2.0.
#
# usage: bash tools/fasta36_simd/build.sh            (needs git, patch, make, gcc; downloads the tag from GitHub)
#        FASTA36_SRC=/path/to/fasta36/clone bash ...  (use a local clone of github.com/wrpearson/fasta36 instead)
# After the build it compares the patched and an unpatched build on a planted-copy toy (sorted -m 8CB rows must be
# identical) and installs bin/ssearch36 only if they are.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TAG=fasta-v36.3.8g
CF="-march=nocona -mtune=haswell -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe"
# the source needs C17 or older (gcc 15 defaults to C23); gcc before 8 does not know gnu17, its default (gnu11) is fine
if echo 'int x;' | gcc -std=gnu17 -x c -c -o /dev/null - 2> /dev/null; then CF="$CF -std=gnu17"; fi
work=$(mktemp -d "${TMPDIR:-/tmp}/fasta36_simd.XXXXXX")
trap 'rm -rf "$work"' EXIT

if [[ -n "${FASTA36_SRC:-}" ]]; then
  src=$FASTA36_SRC
else
  git clone -q https://github.com/wrpearson/fasta36.git "$work/clone"
  src=$work/clone
fi
for v in plain simd; do
  mkdir -p "$work/$v"
  git -C "$src" archive "$TAG" | tar -x -C "$work/$v"
done
(cd "$work/simd" && patch -p1 -s < "$here/sw_fwd_simd.diff")
(cd "$work/plain/src" && make -s -f ../make/Makefile.linux64_sse2 ssearch36 CC="gcc $CF" LIB_M=-lm > ../make.log 2>&1) \
  || { echo "build.sh: unpatched build failed, see $work/plain/make.log" >&2; trap - EXIT; exit 1; }
(cd "$work/simd/src" && make -s -f ../make/Makefile.linux64_sse2 ssearch36 CC="gcc $CF -DSW_FWD_SIMD" LIB_M=-lm > ../make.log 2>&1) \
  || { echo "build.sh: patched build failed, see $work/simd/make.log" >&2; trap - EXIT; exit 1; }

# self-check: random DNA with planted, mutated copies of a 200-bp query (several per window, both strands)
awk 'BEGIN { srand(7); split("A C G T", b, " ")
  q = ""; for (i = 0; i < 200; i++) q = q b[int(rand() * 4) + 1]
  print ">q" > "'"$work"'/q.fa"; print q > "'"$work"'/q.fa"
  for (w = 1; w <= 300; w++) {
    s = ""; for (i = 0; i < 3000; i++) s = s b[int(rand() * 4) + 1]
    for (k = 0; k < 3; k++) {
      c = ""; for (i = 1; i <= 200; i++) { x = substr(q, i, 1); r = rand()
        if (r < 0.12) x = b[int(rand() * 4) + 1]; else if (r < 0.14) x = ""; else if (r < 0.16) x = x b[int(rand() * 4) + 1]
        c = c x }
      if (rand() < 0.5) { t = ""; for (i = length(c); i >= 1; i--) t = t substr("TGCA", index("ACGT", substr(c, i, 1)), 1); c = t }
      p = int(rand() * 2700); s = substr(s, 1, p) c substr(s, p + length(c) + 1)
    }
    print ">w" w > "'"$work"'/w.fa"; print substr(s, 1, 3000) > "'"$work"'/w.fa" } }'
for v in plain simd; do
  "$work/$v/bin/ssearch36" -g -3 -T 2 -Q -n -z 3 -E "1e-6 1e-6" -w 95 -W 70 -m 8CB "$work/q.fa" "$work/w.fa" 3 \
    < /dev/null 2> /dev/null | awk '!/^#/' | LC_ALL=C sort > "$work/$v.tab"
done
n=$(awk 'END { print NR }' "$work/simd.tab")
if [[ "$n" -eq 0 ]] || ! cmp -s "$work/plain.tab" "$work/simd.tab"; then
  echo "build.sh: self-check FAILED (patched and unpatched rows differ, or no rows: $n); nothing installed" >&2
  exit 1
fi
mkdir -p "$here/bin"
cp "$work/simd/bin/ssearch36" "$here/bin/ssearch36"
echo "build.sh: self-check passed ($n identical rows); installed $here/bin/ssearch36 ($TAG + sw_fwd_simd.diff)"
