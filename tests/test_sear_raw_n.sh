#!/usr/bin/env bash
# test_sear_raw_n.sh [WORKDIR] - sear's raw Smith-Waterman scorer (SEAR_RAWFN, SEAR_CUT_SCORE=raw) on alignments that contain
# N. ssearch36 scores N against any base, and N against N, as -1 (not -4 as a mismatch; 2026-12-13, docs/WINDOW_SIZE.md).
# Toy: one 200-bp element; windows with single Ns, a 20-bp N block replacing sequence, N runs of 10-100 bases inserted into
# the copy (aligned as gaps), lowercase n. Every HSP's raw() score must equal the SW score ssearch36 prints in -m 9c.
# Known limit, reported but not required: a query that itself carries N. BTOP writes N:N columns as identities, so raw()
# counts them +5 where ssearch36 counts -1 (sear warns in raw mode when the query has N). Needs ssearch36.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SEAR=${SEAR:-$(dirname "$HERE")/sear}
W=${1:-${TMPDIR:-/tmp}/sear_raw_n_toy}; rm -rf "$W"; mkdir -p "$W"; cd "$W" || exit 1
awk 'function rnd(n,   s, i) { s = ""; for (i = 0; i < n; i++) s = s substr("ACGT", int(rand() * 4) + 1, 1); return s }
     function nn(n, ch,   s, i) { s = ""; for (i = 0; i < n; i++) s = s ch; return s }
     BEGIN { srand(5); e = rnd(200); printf ">q\n%s\n", e > "q.fa"; printf ">qN\n%s\n", substr(e, 1, 29) "NN" substr(e, 32) > "qN.fa"
       c = ""; for (i = 1; i <= 200; i++) { x = substr(e, i, 1); if (rand() < 0.10) { do y = substr("ACGT", int(rand() * 4) + 1, 1); while (y == x); x = y }; c = c x }
       n1 = c; split("20 60 100 140 180", P, " "); for (k = 1; k <= 5; k++) n1 = substr(n1, 1, P[k] - 1) "N" substr(n1, P[k] + 1)
       w["N1x5"] = n1; w["sub20N"] = substr(c, 1, 90) nn(20, "N") substr(c, 111); w["lower20n"] = substr(c, 1, 90) nn(20, "n") substr(c, 111)
       w["ins10N"] = substr(c, 1, 100) nn(10, "N") substr(c, 101); w["ins50N"] = substr(c, 1, 100) nn(50, "N") substr(c, 101)
       w["ins100N"] = substr(c, 1, 100) nn(100, "N") substr(c, 101); w["NNat30"] = substr(c, 1, 29) "NN" substr(c, 32)
       w["clean"] = c
       for (k in w) printf ">%s\n%s\n", k, substr(rnd(500) w[k] rnd(3000), 1, 3000) > "w.fa" }'
RAWFN=$(awk '/^SEAR_RAWFN=\047/{f=1; sub(/^SEAR_RAWFN=\047/, "")} f{ if (/return s }\047$/) { sub(/\047$/, ""); print; exit } print }' "$SEAR")
[[ -n "$RAWFN" ]] || { echo "test_sear_raw_n: FAIL (SEAR_RAWFN not found in $SEAR)"; exit 1; }
: > btop.txt; : > sw.txt
for Q in q qN; do
  ssearch36 -g -3 -T 2 -Q -n -z 3 -E 1e-3 -w 95 -W 70 -m 8CB "$Q.fa" w.fa 3 2> /dev/null < /dev/null \
    | awk -F'\t' -v Q="$Q" "$RAWFN"' !/^#/ && NF >= 13 { print Q, $2, raw($13) }' >> btop.txt
  ssearch36 -g -3 -T 2 -Q -n -z 3 -E 1e-3 -w 95 -W 70 -m 9c -d 0 "$Q.fa" w.fa 3 2> /dev/null < /dev/null \
    | awk -v Q="$Q" '/^[A-Za-z0-9]+ / && !/^(The|Smith|Query|Library|Algorithm|Parameters|Scan|Statistics|statistics|Expectation|Altschul)/ { for (i = 2; i <= NF; i++) if ($i ~ /^\[[fr]\]$/) { w = $1; print Q, w, $(i + 1); break }; next }
                     /^\+- / && w != "" { print Q, w, $2 }' >> sw.txt
done
awk '$1 == "q"' btop.txt | sort -k2,2 -k3,3n > b.s; awk '$1 == "q"' sw.txt | sort -k2,2 -k3,3n > s.s
echo "query with NN (known limit): $(sort btop.txt | awk '$1 == "qN"' | sort -k2,2 -k3,3n | diff - <(awk '$1 == "qN"' sw.txt | sort -k2,2 -k3,3n) | awk '/^</' | awk 'END{print NR}') HSPs differ"

n=$(awk 'END{print NR}' b.s); m=$(awk 'END{print NR}' s.s); d=$(diff b.s s.s | awk '/^[<>]/' | awk 'END{print NR}')
withn=$(for Q in q; do ssearch36 -g -3 -T 2 -Q -n -z 3 -E 1e-3 -w 95 -W 70 -m 8CB "$Q.fa" w.fa 3 2> /dev/null < /dev/null; done | awk -F'\t' '!/^#/ && toupper($13) ~ /N/' | awk 'END{print NR}')
echo "HSPs: BTOP $n, ssearch36 SW $m, with N in the BTOP $withn, lines differing $d"
if [[ $n -ge 8 && $n -eq $m && $d -eq 0 && $withn -ge 6 ]]; then echo "test_sear_raw_n: PASS"
else echo "test_sear_raw_n: FAIL"; diff b.s s.s | awk 'NR<=12'; exit 1; fi
