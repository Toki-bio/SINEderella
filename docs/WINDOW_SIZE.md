# sear window size: test of 1-kb windows (branch `sear-window-size`, 2026-12-13)

The owner asked for this test on 2026-12-13: "i am using sear for long time so it need to be extensively tested and
understood. run branch".

## What the branch changes

`sear` now reads two settings: `SEAR_WIN` (window length, default 3000) and `SEAR_STEP` (step, default 2000).
- **Default run:** without the two variables, the windows are the 3,000 / 2,000 used since the 2026-10-14 audit, so the
  output is unchanged. The one difference is that splits made by an older sear in the same directory are cut once again,
  because the stamp now also records the window layout.
- **Layout checks:** `SEAR_STEP` must be smaller than `SEAR_WIN`. If a query is longer than the overlap
  (`SEAR_WIN - SEAR_STEP`), sear prints a warning. The length rule is applied per window, so such a copy can lie whole in
  no window. That is why the 2026-10-14 audit chose 3 kb with a 1-kb overlap.

## Why test shorter windows (one hedgehog chromosome, NC_080169.1)

Source: knowlege `methods/exact-repeat-masking/sine_prefilter/README.md`, sections from "Where ssearch36 spends its time"
on.

- **Where the time goes:** with alignments, ssearch36 took 139 s; scores alone took 10 s. So 93 % of its time is the
  scalar re-alignment of each hit over its whole window, and that cost grows with the window length.
- **Speed and copies** (8 consensuses in one call, the same acceptance rule throughout):

  | layout | time | copies kept from the 3-kb run | extra copies |
  |---|---|---|---|
  | 3 kb, 1-kb overlap | 190 s | all 72,881 | – |
  | 1 kb, 400-bp overlap | 116 s | all but 77 | 1,824 |

- **The extra copies are real:** 1,420 of 1,608 extra loci (88 %) pass when searched alone, against 1,607 of 1,608
  control loci.
- **Why long windows miss them:** once the best copy in a window is aligned, ssearch36 reports a further copy only above
  `repeat_thresh`, which is derived from `e_cut_r` and grows with the window length (knowlege digest `ssearch36-fasta36`,
  genome-scan-behaviour.md, section 5). Weaker second copies in long, crowded windows are therefore dropped.

## Test plan (each step reads the previous step's files)

1. **Identity:** with the defaults, the branch gives the same output as `main` on a small genome (byte comparison of
   the BED and bnk files).
2. **The real sear on the chromosome, main against branch:** the branch run uses `SEAR_WIN=1000 SEAR_STEP=600`, each
   consensus is searched alone as step 1 does, and the comparison covers time, the per-query cut and the loci.
3. **Mechanism:** main's 3-kb windows with a looser `e_cut_r`, set through ssearch36's two-value `-E`. This uses a
   scratch copy and is not in the branch. If the extra loci come back with 3-kb windows, the cause is confirmed.
4. **The whole hedgehog genome**, main against branch, with both runs fresh.
5. **A sparse genome** (*D. valentini*), main against branch.
6. **Planted copies** at known divergence and in crowded arrays, to get recall that does not depend on the reference.

Results are added below as each step finishes.

## Results

Work dir: therioserver:/home/toki/tmp/sear_winsz/ (`steps123.log`, `step4.log`).
- **main:** the sear of /home/toki/SINEderella_f552308, byte-identical to origin/main.
- **branch:** /home/toki/SINEderella_winsz_7ba1dfd.
- **Settings:** 16 threads; the 8 hedgehog consensuses of run_20261209_175858, each searched alone.

**Step 1, identity.** On contig NW_026647136.1 with default settings, all 24 output files (`.bed`, `.bnk`, `.rawhits.tsv`)
are identical to main's.

**Step 2, chromosome NC_080169.1, the real sear.**

| run | time | loci |
|---|---|---|
| main, 3 kb / 2 kb | 281 s | 76,079 |
| branch, `SEAR_WIN=1000 SEAR_STEP=600`, its own cuts | 176 s | 75,736: 725 of main's lost, 401 new |
| branch geometry with main's cuts imposed (scratch copy) | 171 s | 76,047: 76,074 of main's 76,079 kept, 21 new |

- **With its own cuts:** almost every difference comes from the per-query cut, which sear recomputes from shuffled
  windows of the new size.
  - e1-1: 59.0 to 55.9 bits, 2,622 more hits.
  - e1-2: 57.7 to 59.7 bits, 978 fewer.
  - e1-3: 59.7 to 61.3 bits, 745 fewer.
- **With the cuts held equal:** the 1-kb windows reproduce main's loci to 99.99 % and are 1.64x faster.

**Step 3, mechanism.** main's 3-kb windows with ssearch36 `-E "1e-6 0.1"` (a looser `e_cut_r`):
- 76,083 loci, against main's 76,079;
- 0 of the branch's 401 new loci appear.

So the extra-copy gate (`repeat_thresh`) does not limit sear here. The "extra real copies" seen in the earlier plain
ssearch36 test (2.5-kb windows, no sear cut) are not reproduced by the real sear, and their cause is not established.

**The per-query cut is unstable already in main.** The cut is a Gumbel fit to the best scores of the first 2,000 shuffled
windows of part 1: cut = mu + beta x ln(windows per part / 2) (`tools/shuffle_cut.py`). For the whole genome, part 1
covers only the first few Mb.

Recomputed on the same chromosome from parts 1, 5, 10, 15 and 20:

| consensus | 3-kb windows | 1-kb windows |
|---|---|---|
| e1-1 | 59.0 59.1 59.1 60.6 59.1 | 55.9 60.2 58.3 60.3 60.2 |
| e1-2 | 57.7 62.1 57.7 58.5 58.5 | 59.7 59.7 60.2 62.1 60.2 |
| e1-3 | 59.7 58.2 60.2 58.2 58.2 | 61.3 59.4 57.4 59.3 57.4 |
| e2-1 | 53.3 56.9 54.9 56.4 54.9 | 62.3 57.5 59.9 58.3 55.9 |
| e2-3longA | 68.4 67.9 64.8 66.4 68.5 | 66.3 69.2 69.2 71.1 66.8 |
| e2-3longB | 62.1 60.9 64.1 62.1 62.1 | 63.8 68.2 63.0 61.4 65.4 |
| e2-4 | 54.0 56.0 54.0 56.0 56.0 | 57.5 59.4 59.9 59.9 55.5 |
| e2-4long | 58.2 58.7 56.7 56.7 58.7 | 62.0 62.0 64.0 62.0 59.6 |

- **Control:** the part-1 values equal the cuts in sear's own logs.
- **Spread:** the cut moves by up to about 4 bits with the region the shuffled windows come from (6 bits with 1-kb windows).
- **Effect:** a 2-bit change moved e1-2 by 978 of 19,572 loci (5 %).

**Open decision for the owner:** how the cut should be set before the window size can change. For example:
- compute it from 3-kb shuffled windows whatever the search windows are; or
- take the shuffled windows from across the whole genome instead of the start of part 1.

Both change results and are his call.
