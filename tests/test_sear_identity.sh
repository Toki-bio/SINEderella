#!/usr/bin/env bash
# test_sear_identity.sh [WORKDIR] - sear's own identity (SEAR_IDENTITY=own, SEAR_IDFN; 2026-12-13, docs/WINDOW_SIZE.md):
# 100 x matches / (matches + mismatches) from the BTOP string, gap columns and columns with N left out, rounded in single
# precision as ssearch36 36.3.8g does. Part 1: fixed BTOP strings with known answers (no ssearch36 needed). Part 2: every HSP
# of a toy search must carry the identity ssearch36 itself prints; a FASTA36 build that counts gap columns in its identity
# (newer builds do, unless -XG) fails part 2 - sear's own identity then keeps the old convention, which is the point.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SEAR=${SEAR:-$(dirname "$HERE")/sear}
W=${1:-${TMPDIR:-/tmp}/sear_identity_toy}; rm -rf "$W"; mkdir -p "$W"; cd "$W" || exit 1
IDFN=$(awk '/^SEAR_IDFN=\047/{f=1; sub(/^SEAR_IDFN=\047/, "")} f{ if (/\047$/) { sub(/\047$/, ""); print; exit } print }' "$SEAR")
[[ -n "$IDFN" ]] || { echo "test_sear_identity: FAIL (SEAR_IDFN not found in $SEAR)"; exit 1; }
# part 1: BTOP string, expected identity. 101 matches + 59 mismatches = 63.125, printed 63.13 by single-precision rounding;
# 99 + 61 = 61.875, printed 61.87; gap columns (-A, A-) and pairs with N do not count; N:N is shown as identity by BTOP.
cat > known.txt <<'EOF'
100	100.00
50AC50	99.01
10-A-C10	100.00
10A-10TG5	96.15
5NA5AN5	100.00
4CT3TA2	81.82
EOF
awk 'BEGIN{ s = "101"; for (i = 0; i < 59; i++) s = s "AC"; print s "\t63.13"; s = "99"; for (i = 0; i < 61; i++) s = s "AC"; print s "\t61.87" }' >> known.txt
bad=$(awk -F'\t' "$IDFN"' { o = ident($1); if (o != $2) { n++; print "  known " $1 " expected " $2 " got " o > "/dev/stderr" } } END { print n + 0 }' known.txt)
echo "part 1: $(awk 'END{print NR}' known.txt) fixed BTOP strings, wrong $bad"
# part 2: toy search, own identity against ssearch36's column
awk 'function rnd(n,   s, i) { s = ""; for (i = 0; i < n; i++) s = s substr("ACGT", int(rand() * 4) + 1, 1); return s }
     function mut(x, p, pind,   o, i, c, r, b) { o = ""
       for (i = 1; i <= length(x); i++) { c = substr(x, i, 1); r = rand()
         if (r < pind / 2) continue
         if (r < pind) o = o rnd(1 + int(rand() * 6))
         if (rand() < p) { do b = substr("ACGT", int(rand() * 4) + 1, 1); while (b == c); c = b }
         o = o c }
       return o }
     BEGIN { srand(13); e = rnd(200); printf ">q\n%s\n", e > "q.fa"
       for (i = 0; i < 60; i++) { s = rnd(300); for (k = 0; k < 3; k++) s = s mut(e, 0.02 + rand() * 0.33, rand() * 0.08) rnd(200)
         if (i % 10 == 0) s = substr(s, 1, 400) "NNNNNNNNNN" substr(s, 411)
         printf ">w%02d\n%s\n", i, substr(s rnd(3000), 1, 3000) > "w.fa" } }'
ssearch36 -g -3 -T 2 -Q -n -z 3 -E 10 -w 95 -W 70 -m 8CB q.fa w.fa 3 2> /dev/null < /dev/null \
  | awk -F'\t' "$IDFN"' !/^#/ && NF >= 13 { n++; if ($13 ~ /-/) g++; o = ident($13); o2 = ident($13, ($8 > $7 ? $8 - $7 : $7 - $8) + 1, ($10 > $9 ? $10 - $9 : $9 - $10) + 1); if (o != $3 || o2 != $3) { d++; if (d <= 5) print "  HSP " $2 " ssearch36 " $3 " own " o " own with spans " o2 > "/dev/stderr" } }
      END { printf "%d %d %d\n", n + 0, g + 0, d + 0 }' > p2.txt
read -r n g d < p2.txt
echo "part 2: toy HSPs $n (with gaps $g), own identity differs from ssearch36 in $d"
if [[ $bad -eq 0 && $n -ge 100 && $g -ge 50 && $d -eq 0 ]]; then echo "test_sear_identity: PASS"
elif [[ $bad -eq 0 && $d -gt 0 ]]; then echo "test_sear_identity: FAIL (part 2): this ssearch36 build prints another identity than 36.3.8g; sear's own identity is unaffected, but outputs made with SEAR_IDENTITY=ssearch will differ"; exit 1
else echo "test_sear_identity: FAIL"; exit 1; fi
