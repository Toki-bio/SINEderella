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
