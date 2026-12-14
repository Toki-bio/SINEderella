#!/usr/bin/env bash
# test_sear_raw_score.sh [WORKDIR] - SEAR_CUT_SCORE=raw (2026-12-13, docs/WINDOW_SIZE.md) recomputes the Smith-Waterman score
# of every hit from its BTOP string, because ssearch36 36.3.8g prints no raw score. This test runs sear's own scoring
# function (SEAR_RAWFN, cut out of the script) on ssearch36 -m 8CB output and compares it with the scores ssearch36 itself
# prints in -m 9c (primary and secondary HSPs of every window), then runs sear in both modes on the same toy.
# Toy: 30 windows of 3 kb, each with copies of a 200-bp element carrying substitutions and indels of 1-6 bp.
# Needs what sear needs (ssearch36, bedtools, samtools, seqkit).
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SEAR=${SEAR:-$(dirname "$HERE")/sear}
W=${1:-${TMPDIR:-/tmp}/sear_raw_score_toy}; rm -rf "$W"; mkdir -p "$W/run"; cd "$W" || exit 1
# toy, written in awk (fixed seed; mawk and gawk give different but equally valid toys): 30 windows of 3,000 bp, each with
# 3 copies of a 200-bp element carrying 2-30 % substitutions and up to 6 % indel events (insertions of 1-6 bases,
# single-base deletions), then 3 Mb of random filler so that every part has >= 30 shuffled windows and sear fits a cut.
# All sequence lines are 60 bases (samtools faidx needs equal line lengths); nothing long is built in memory (mawk).
awk 'function rnd(n,   s, i) { s = ""; for (i = 0; i < n; i++) s = s substr("ACGT", int(rand() * 4) + 1, 1); return s }
     function mut(x, p, pind,   o, i, c, r, b) { o = ""
       for (i = 1; i <= length(x); i++) { c = substr(x, i, 1); r = rand()
         if (r < pind / 2) continue
         if (r < pind) o = o rnd(1 + int(rand() * 6))
         if (rand() < p) { do b = substr("ACGT", int(rand() * 4) + 1, 1); while (b == c); c = b }
         o = o c }
       return o }
     BEGIN { srand(11); e = rnd(200); printf ">cons\n%s\n", e > "q.fa"; print ">c1" > "run/gen.fa"
       for (i = 0; i < 30; i++) { s = rnd(300)
         for (k = 0; k < 3; k++) s = s mut(e, 0.02 + rand() * 0.28, rand() * 0.06) rnd(200 + int(rand() * 401))
         s = substr(s rnd(3000), 1, 3000); printf ">w%02d\n%s\n", i, s > "win.fa"
         for (j = 1; j <= 3000; j += 60) print substr(s, j, 60) > "run/gen.fa" }
       for (i = 0; i < 50000; i++) print rnd(60) > "run/gen.fa"
       close("q.fa"); close("win.fa"); close("run/gen.fa") }'
RAWFN=$(awk '/^SEAR_RAWFN=\047/{f=1; sub(/^SEAR_RAWFN=\047/, "")} f{ if (/return s }\047$/) { sub(/\047$/, ""); print; exit } print }' "$SEAR")
[[ -n "$RAWFN" ]] || { echo "test_sear_raw_score: FAIL (SEAR_RAWFN not found in $SEAR)"; exit 1; }
ssearch36 -g -3 -T 2 -Q -n -z 3 -E 10 -b 2000 -w 95 -W 70 -m 8CB q.fa win.fa 3 2> /dev/null \
  | awk -F'\t' "$RAWFN"' !/^#/ && NF >= 13 { print $2, raw($13) }' | sort -k1,1 -k2,2n > btop.txt
ssearch36 -g -3 -T 2 -Q -n -z 3 -E 10 -b 2000 -w 95 -W 70 -m 9c -d 0 q.fa win.fa 3 2> /dev/null \
  | awk '/^w[0-9][0-9] / { w = $1; for (i = 2; i <= NF; i++) if ($i ~ /^\[[fr]\]$/) { print w, $(i + 1); break }; next }
         /^\+- / && w != "" { print w, $2 }' | sort -k1,1 -k2,2n > sw.txt
n=$(awk 'END{print NR}' btop.txt); m=$(awk 'END{print NR}' sw.txt); d=$(diff btop.txt sw.txt | awk '/^[<>]/' | awk 'END{print NR}')
gaps=$(ssearch36 -g -3 -T 2 -Q -n -z 3 -E 10 -b 2000 -w 95 -W 70 -m 8CB q.fa win.fa 3 2> /dev/null | awk -F'\t' '!/^#/ && $13 ~ /-/' | awk 'END{print NR}')
echo "BTOP scores $n, ssearch36 SW scores $m (HSPs with gaps: $gaps), lines differing: $d"
cd run || exit 1
SEAR_CUT_SCORE=bits bash "$SEAR" ../q.fa gen.fa 0.5 30 20 > bits.log 2>&1; cp gen-q.bed bits.bed 2> /dev/null || : > bits.bed
SEAR_CUT_SCORE=raw bash "$SEAR" ../q.fa gen.fa 0.5 30 20 > raw.log 2>&1; cp gen-q.bed raw.bed 2> /dev/null || : > raw.bed
nb=$(awk 'END{print NR}' bits.bed); nr=$(awk 'END{print NR}' raw.bed)
echo "sear bits: $(awk '/^cut for/' bits.log) -> $nb loci"; echo "sear raw:  $(awk '/^cut for/' raw.log) -> $nr loci"
if [[ $n -gt 50 && $n -eq $m && $d -eq 0 && $gaps -gt 0 && $nb -ge 60 && $nr -ge 60 ]] && awk '/^cut for/ && $4 + 0 > 0 && /raw SW score/{f=1} END{exit !f}' raw.log; then
  echo "test_sear_raw_score: PASS"
else echo "test_sear_raw_score: FAIL"; diff btop.txt sw.txt | awk 'NR<=10'; tail -3 raw.log; exit 1; fi
