#!/usr/bin/env bash
# test_sear_recall.sh [WORKDIR] - what sear finds on a synthetic genome with copies planted at known places, compared with
# tests/data/sear_recall_expected.tsv. Any difference (fewer OR more copies found, false loci) fails: a change in what sear
# finds is a result change and needs the owner's decision (owner's change rules, 2026-11-27); if the change is accepted,
# replace the expected table with the new one (printed, and kept as WORKDIR/recall.tsv).
# Genome (python random, seed 11, so the same on every machine): 3 random sequences (2.5 Mb, 400 kb, 100 kb). Query: a
# random 260-bp element. Planted, each in its own 6-kb slot, strand random, substitutions at rate d and insertions and
# deletions each at rate d/20:
#   d00 .. d35   40 full-length copies at d = 0, 5, ..., 35 %
#   pair         20 slots with two 10 % copies 300 bp apart (two copies in one window: ssearch36's second E-value gate)
#   cut90/cut70  20 copies at 10 % cut to 90 % / 70 % of the query (sear keeps hits of >= 0.8 x query length)
#   weak         60 copies at 20 % substitutions with insertions and deletions each at a rate drawn from 3-12 %: low
#                scores (many gap openings) while sear's identity, which leaves gaps out, stays high
#   wpair        40 slots with a 10 % copy, 50 bp, then a weak copy (a weak second copy in one window)
# Limit: every planted copy that passes sear's identity and length rules scores far above the cut (lowest 137 bits, cut
# about 50 bits, 2026-12-15), so this test does not probe the cut region: the change to -E "1e-6 1e-6" (bae670e), which
# only matters for second copies scoring between the cut and E = 1e-7, gives the same table before and after.
# In the table the second copy of each pair is counted apart (pair2, wpair2). A copy counts as found when a BED locus overlaps it; a false locus overlaps no copy.
# Needs what sear needs (ssearch36, bedtools, samtools, seqkit, python3). About 5 s with THREADS=16.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SEAR=${SEAR:-$(dirname "$HERE")/sear}
EXP="$HERE/data/sear_recall_expected.tsv"
W=${1:-${TMPDIR:-/tmp}/sear_recall_toy}; rm -rf "$W"; mkdir -p "$W"; cd "$W" || exit 1
python3 - <<'PY'
import random
R = random.Random(11)
rnd = lambda n: "".join(R.choice("ACGT") for _ in range(n))
def mut(s, d, ind=None):
    ind = d / 20 if ind is None else ind
    o = []
    for c in s:
        if R.random() < ind: continue                             # deletion
        o.append(R.choice("ACGT".replace(c, "")) if R.random() < d else c)
        if R.random() < ind: o.append(R.choice("ACGT"))           # insertion
    return "".join(o)
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
q = rnd(260)
open("q.fa", "w").write(">elem\n%s\n" % q)
plan = []
for d in range(0, 40, 5): plan += [("d%02d" % d, [(d / 100, 1.0, None)])] * 40
plan += [("pair", [(0.10, 1.0, None), (0.10, 1.0, None)])] * 20
plan += [("weak", [(0.20, 1.0, "w")])] * 60
plan += [("wpair", [(0.10, 1.0, None), (0.20, 1.0, "w")])] * 40
plan += [("cut90", [(0.10, 0.9, None)])] * 20 + [("cut70", [(0.10, 0.7, None)])] * 20
R.shuffle(plan)
lens = [("s1", 2500000), ("s2", 400000), ("s3", 100000)]
slots = [(c, i) for c, L in lens for i in range(0, L - 6000 + 1, 6000)]
assert len(slots) >= len(plan)
use = dict(zip(R.sample(slots, len(plan)), plan))
truth = open("truth.tsv", "w")
fa = open("gen.fa", "w")
for c, L in lens:
    seq, pos = [], 0
    for i in range(0, L - 6000 + 1, 6000):
        if (c, i) not in use: continue
        cls, cps = use[(c, i)]
        p = i + R.randrange(200, 1500)
        seq.append(rnd(p - pos)); pos = p
        for k, (d, f, w) in enumerate(cps):
            n = int(round(len(q) * f)); s0 = R.randrange(0, len(q) - n + 1)
            cp = mut(q[s0:s0 + n], d, R.uniform(0.03, 0.12) if w else None)
            st = R.choice("+-")
            if st == "-": cp = rc(cp)
            truth.write("%s\t%d\t%d\t%s\t%s\n" % (c, pos, pos + len(cp), cls + ("2" if k else ""), st))
            seq.append(cp); pos += len(cp)
            if k + 1 < len(cps):
                g = 300 if cls == "pair" else 50
                seq.append(rnd(g)); pos += g
    seq.append(rnd(L - pos))
    fa.write(">%s\n%s\n" % (c, "".join(seq)))
PY
bash "$SEAR" q.fa gen.fa > sear.log 2>&1 < /dev/null
BED=gen-q.bed
[[ -f "$BED" ]] || { tail -5 sear.log; echo "test_sear_recall: FAIL (sear wrote no $BED)"; exit 1; }
awk -F'\t' -v OFS='\t' '
  FNR == NR { n++; c[n] = $1; s[n] = $2; e[n] = $3; k[n] = $4; T[$4]++; next }
  { hit = 0; for (i = 1; i <= n; i++) if (c[i] == $1 && $2 < e[i] && $3 > s[i]) { f[i] = 1; hit = 1 } if (!hit) fp++ ; loci++ }
  END { for (i = 1; i <= n; i++) H[k[i]] += f[i]
        print "class", "found", "planted"
        m = split("d00 d05 d10 d15 d20 d25 d30 d35 pair pair2 cut90 cut70 weak wpair wpair2", o, " ")
        for (j = 1; j <= m; j++) print o[j], H[o[j]] + 0, T[o[j]] + 0
        print "false_loci", fp + 0, "-"; print "all_loci", loci + 0, "-" }' truth.tsv "$BED" > recall.tsv
cat recall.tsv
awk '/^cut for /' sear.log
if [[ ! -f "$EXP" ]]; then echo "test_sear_recall: FAIL (no expected table $EXP; this run's table is $W/recall.tsv)"; exit 1; fi
if cmp -s "$EXP" recall.tsv; then echo "test_sear_recall: PASS (same as tests/data/sear_recall_expected.tsv)"
else echo "expected:"; cat "$EXP"; echo "test_sear_recall: FAIL (what sear finds changed; a result change needs the owner's decision)"; exit 1; fi
