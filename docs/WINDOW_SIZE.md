# sear window size: test of 1-kb windows (branch `sear-window-size`, 2026-12-13)

The owner asked for this test on 2026-12-13: "i am using sear for long time so it need to be extensively tested and
understood. run branch".

## What the branch changes

`sear` now reads two settings: `SEAR_WIN` (window length, default 3000) and `SEAR_STEP` (step, default 2000).
- **Default run:** without the two variables, the windows are the 3,000 / 2,000 used since the 2026-10-14 audit, so the
  output is unchanged. The one difference is that splits made by an older sear in the same directory are cut once again,
  because the stamp now also records the window layout.
- **Layout checks:** `SEAR_STEP` must be smaller than `SEAR_WIN`. If a query is longer than the overlap
  (`SEAR_WIN - SEAR_STEP`), sear prints a warning. The length rule is applied per window: a copy of genomic span s lies
  with >= 0.8 L in one window if the overlap is >= 1.6 L - s, i.e. 0.6 L for a full-length copy and 0.8 L for the shortest
  accepted one (geometry pointed out by ChatGPT, 2026-12-13; the warning at L is conservative). The 2026-10-14 audit chose
  3 kb with a 1-kb overlap.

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
windows of part 1: cut = mu + beta x ln(windows per part / 2) (`tools/shuffle_cut.py`). `seqkit split2 -p 20` deals the
windows to the parts in turn (part 1 = windows 1, 21, 41, ...; checked on a toy), so the 2,000 windows come from the first
40,000 windows: about the first 80 Mb of the genome with 3-kb windows, about 24 Mb with 1-kb windows.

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
- **Spread:** the cut moves by up to about 4 bits between parts (6 bits with 1-kb windows). On one chromosome every part
  draws its windows from the same stretch in turn, so this is the sampling noise of the fit to 2,000 maxima, not a
  difference between regions.
- **Effect:** a 2-bit change moved e1-2 by 978 of 19,572 loci (5 %).

**Open decision for the owner:** how the cut should be set before the window size can change. For example:
- compute it from 3-kb shuffled windows whatever the search windows are; or
- take the shuffled windows from across the whole genome instead of the start of part 1.

Both change results and are his call. On 2026-12-13 the owner said "yes, test both". Both are now optional settings
(commit 01cca88; unset = unchanged): `SEAR_CUT_WIN` / `SEAR_CUT_STEP` set the shuffled windows' size,
`SEAR_CUT_SAMPLE=spread` takes them evenly from the whole bank, and `SHUFFLE_N` sets how many.

Results (`/home/toki/tmp/sear_winsz/cut_tests.log`, branch 01cca88):
- **Control:** defaults on the contig are identical to main (24 of 24 files).
- **Chromosome, 1-kb search windows with the cut from 3-kb windows:** the cuts equal main's for all 8 queries. Main's loci
  kept 76,074 of 76,079; 21 extra.
- **Chromosome, spread sample, 3-kb windows:** cuts change by up to 2 bits. Main's loci kept 75,918 of 76,079 (99.8 %);
  the spread run's loci kept by main 75,944 of 75,948.
- **Chromosome, spread sample, 1-kb windows with the cut from 3-kb windows:** 99.98 % the same loci as the spread run
  with 3-kb windows.
- **Whole genome, cut per consensus** (sear `-k -s 1`; the first column is the run's own log, the control):

  | consensus | run log | part 1, 3 kb | spread, 3 kb | spread, 3 kb, 10,000 windows | part 1, 1 kb | spread, cut from 3 kb, 1-kb search |
  |---|---|---|---|---|---|---|
  | e1-1 | 69.8 | 69.8 | 69.8 | 69.8 | 69.6 | 69.8 |
  | e1-2 | 66.2 | 66.2 | 66.2 | 66.2 | 66.4 | 66.2 |
  | e1-3 | 69.3 | 69.3 | 68.9 | 66.8 | 69.8 | 68.9 |
  | e2-1 | 63.9 | 63.9 | 63.9 | 67.0 | 67.9 | 63.9 |
  | e2-3longA | 80.0 | 80.0 | 83.4 | 77.9 | 81.7 | 83.4 |
  | e2-3longB | 70.1 | 70.1 | 71.0 | 73.5 | 74.5 | 71.0 |
  | e2-4 | 63.5 | 63.5 | 66.5 | 66.5 | 69.8 | 66.5 |
  | e2-4long | 68.3 | 68.3 | 71.7 | 68.7 | 69.2 | 71.7 |

- **What this shows:**
  - Spreading the sample over the genome does not make the cut stable: 2,000 against 10,000 spread windows still
    differ by 2-3 bits in five of the eight consensuses, and by 5.5 bits in e2-3longA (83.4 against 77.9).
  - The noise of a fit to the top 20 % of 2,000 maxima is about as large as the effect of where the sample comes from.
  - The cut from 3-kb windows makes the search-window size and the cut independent (the control columns agree exactly).

**Step 4, whole hedgehog genome** (`/home/toki/tmp/sear_winsz/step4.log`): 1-kb windows (`SEAR_WIN=1000 SEAR_STEP=600`)
with the run's own per-query cuts imposed, 10 queries, 48 threads. Compared with the run's raw sear output
(`run_20261209_175858/genome.clean_step1/searches/gen-*.bed.before_satellites`, main geometry).
- **Loci:** main 1,868,703, branch 1,866,245. Main's loci kept 1,867,520 (99.94 %); branch loci kept by main 99.98 %.
  1,142 of the 1,183 lost loci are 400 bp or shorter.
- **Two queries make most of the loss:** e1-1 lost 2,631 hits and the 69-bp piece 281-349 lost 1,317. In main, 2,594
  and 1,310 of those hits score exactly the cut (69.8 and 56.4 bits); the branch has none at the cut for these two
  queries. Every other query loses 13-242 hits, almost none near the cut.
- **Cause, checked directly** (`/home/toki/tmp/sear_winsz/bitchk/`): the same alignment, Smith-Waterman score 145, gets
  69.8 bits in a 3,000-bp window and 69.7 in a 1,000-bp window. The 69-bp piece shows the same, 56.4 against 56.3. With
  `-z 3` the bit score depends slightly on the length of the library sequence. A hit lying exactly on a cut printed to
  0.1 bit drops out when the window length changes. This also means that in main, a copy in the shorter last window of a
  contig can score 0.1 bit differently from the same copy elsewhere.
- **Time:** 3,169 s for the branch, against 45.3 min (2,718 s) for the run's own search. The branch ran on a machine
  loaded by other tests (load about 85 of 128 cores), so this is not a speed comparison. The chromosome tests measured
  under equal conditions (1.64x faster) stand.

**Cut rounded up to a whole bit** (owner 2026-12-13: "compare the cuts with round-up instead of 0.1 rounding";
`/home/toki/tmp/sear_winsz/roundup/roundup.log`). Each run cut was raised to the next whole bit (69.8 to 70, 56.4 to 57).
- **Chromosome, real reruns (3-kb and 1-kb windows, each at both cuts):** e1-1 at 69.8 loses 119 loci, 118 of them at
  the cut. At 70 it loses 1. The other queries change little, because raw scores come in steps of about 0.46 bit, so for
  them the rounded cut selects the same raw score as before.
- **Control:** filtering the 0.1-cut output at the rounded cut gives the same loci as a rerun, except 19 of 210,480 lines
  (3 kb) and 33 (1 kb). So the whole-genome figures below, made by filtering, are good to about 0.02 %.
- **Whole genome:**
  - 3-kb loci kept by 1-kb windows: 1,863,417 of 1,863,519 (99.995 %), against 99.937 % at the 0.1 cuts.
  - The e1-1 loss falls from 2,631 to 37 and the piece 281-349 loss from 1,317 to 7.
  - Ties remain possible at any cut: e1-2 at 67 still has 5 lost and 6 extra loci exactly at the cut.
- **Cost of rounding up:** the 3-kb run loses 5,184 merged loci (0.28 %), mostly e1-1, e1-2 and e1-3 (about 2,600, 5,500
  and 5,400 hits), because their cuts rise by 0.2-0.8 bit.
- **Differences that no cut removes:** e2-4long (242 lost, 1,113 extra), e2-3longB (234, 706) and piece 1-280 (120, 455)
  are the same at both cuts. They are real differences between the window sizes.

**Cut on the raw Smith-Waterman score instead of bits** (owner 2026-12-13: "compare the cuts on raw Smith-Waterman
score instead of bits"; `/home/toki/tmp/sear_winsz/rawcut/rawcut.log`, scratch copy `sear_raw`, not in the branch).
- **Getting the raw score:** ssearch36 36.3.8g prints no raw score (`-m 8CBr` adds nothing). It is recomputed from BTOP:
  5 x matches - 4 x mismatches - (12 + 3 x gap length) per gap, from ssearch36's own parameters (+5/-4, open/ext -12/-3).
  - Check 1: the highest recomputed score equals ssearch36's own highest SW score (`-m 9c`) in 195 of 195 windows.
  - Check 2: in 2,000 real 3,000-bp windows every raw score maps to exactly one bit value.
- **Raw cut per query:** the smallest raw score whose bit score in a 3,000-bp window reaches the run's cut. e1-1:
  69.8 bits = raw 145; piece 281-349: 56.4 bits = raw 115. One raw unit is about 0.46 bit.
- **Chromosome NC_080169.1, 10 queries, the run's own cuts, all four runs real:**

  | query | bit cut: 3 kb vs 1 kb lost / extra | raw cut: 3 kb vs 1 kb lost / extra |
  |---|---|---|
  | e1-1 | 119 / 4 | 1 / 4 |
  | piece 281-349 | 65 / 0 | 0 / 1 |
  | the other 8 | 0-10 / 0-27, identical under both cuts | the same |

  - Merged loci, 3-kb loci kept by 1-kb windows: 99.915 % with the bit cut, 99.993 % (76,401 of 76,406) with the raw cut.
  - **Control:** with 3-kb windows the raw cut and the bit cut give exactly the same loci for all 10 queries (0 lost,
    0 extra), and sear_raw in bit mode is identical to the earlier runs. So the raw cut costs nothing at 3 kb, unlike
    rounding up (0.28 % of loci).
- **Conclusion:** the tie losses come from the 0.1-bit dependence of the bit score on window length. A cut on the raw
  score removes them completely and at no cost. What remains between 3-kb and 1-kb windows (5 lost, about 10 extra per
  76,000) is the real effect of the window size. The whole genome was not rerun with the raw cut; the chromosome shows
  the mechanism with every query.
- **Possible change to sear (owner's decision, it changes results):** fit the cut and filter on the raw score, which is
  the same in every window. In main this would also fix the 0.1-bit differences of copies in the shorter last window of a
  contig.

**Raw cut in the branch: `SEAR_CUT_SCORE=raw`** (owner 2026-12-13: "1. Yes. 2. Can it be tested? implement the raw score
cut in the branch"; commits bd49490 and 7c6f025; default stays `bits`; log therioserver
`/home/toki/tmp/sear_raw/rawtest.log`).
- **How it works:** ssearch36 runs with `-m 8CB` (BTOP added as column 13). The shuffled windows' raw scores are fitted
  instead of their bits, and hits are filtered on raw score >= cut. The scorer is one awk function (`SEAR_RAWFN` in `sear`),
  shared by the cut fit and the filter.
- **Tests:**
  - Default mode equals main on the contig: 24 of 24 files.
  - New test `tests/test_sear_raw_score.sh` (toy genome made in awk): 1,050 raw scores from BTOP equal ssearch36's own SW
    scores (797 of them with gaps), 0 differ. Raw mode finds 102 loci and bits mode 104.
  - On the chromosome, default mode is identical to main again: 8 of 8 BED files.
- **Chromosome NC_080169.1, 8 queries, each run fitting its own cut:**
  - Raw mode finds every main locus (76,079 of 76,079) plus 50 more merged loci.
  - Of the extra hits, 523 are in e1-1 and 4 in e2-1; the other 6 queries give exactly main's loci.
  - Cause for e1-1: the bit fit gave 59.0 bits, so a hit needs raw 122 (59.2 bits). The raw fit gave 120.9, so raw 121
    (58.7 bits) passes. 522 of the 523 extra hits score exactly 58.7. The two fits differ by less than one raw step
    (0.46 bit) because the bit scores they are fitted on are rounded to 0.1. That is far smaller than the spread of the cut
    between samples (2-5.5 bits, see test 3).
  - 3-kb against 1-kb windows (cut fitted on 3-kb shuffled windows in both modes):

    | | lost | extra |
    |---|---|---|
    | raw mode, per query | 0-10 | 5-27 |
    | bits mode, per query | 0-10 | 5-27 |
    | raw mode, merged loci kept | 76,114 of 76,119 (99.993 %) | |
    | bits mode, merged loci kept | 76,074 of 76,079 (99.993 %) | |

    With these cuts no query has hits sitting exactly on a bit cut, so both modes give the same small differences. The
    tie losses shown above (e1-1 at 69.8 bits) need a cut that falls exactly on a printed bit value.
- **Time (one run each, machine shared with other users):**

  | windows | bits mode | raw mode | raw / bits |
  |---|---|---|---|
  | 3 kb | 272 s | 344 s | 1.26 |
  | 1 kb | 199 s | 277 s | 1.39 |

  - **Repeated runs** (owner 2026-12-13: "measure raw mode time with repeated runs"; therioserver
    `/home/toki/tmp/sear_rawtime/rawtime.log`):
    - Setup: 3 rounds, 8 queries per run, order alternated between rounds, machine load 50-62 throughout.
    - Control: every repeat gave the same BED files as round 1 (0 of 8 differ in all 12 runs).

    | windows | bits mode, wall s (3 runs) | raw mode, wall s | raw / bits, wall | raw / bits, CPU (user+sys) |
    |---|---|---|---|---|
    | 3 kb | 271, 271, 274 | 341, 343, 342 | 1.26 | 1.02 |
    | 1 kb | 202, 202, 203 | 277, 276, 279 | 1.37 | 1.04 |

    - The extra wall time is the same at both window sizes: 70-75 s per run, about 9 s per query. CPU time grows only
      2-4 %, so the extra time is single-threaded work, not more ssearch36 work.
    - The likely place is the awk that scores the BTOP string of every hit line after the threaded search. That is
      inferred from the timings, not profiled.
  - **Raw scoring only near the cut, `SEAR_RAW_BAND`** (owner 2026-12-13: "yes, score only hits near the cut and test
    it"; therioserver `/home/toki/tmp/sear_band/band.log`; the tested `sear` copy there is byte-identical to the committed
    one, md5 87447f7b...):
    - Rule: a straight line bits = a raw + b is fitted on the shuffled hits (they carry both scores) and the raw cut is
      converted to bits. Hits more than SEAR_RAW_BAND bits (default 3) above it pass and hits more than 3 below fail
      without scoring the BTOP string; only hits inside the band are scored. Bits mode is unchanged.
    - Toy (`tests/test_sear_raw_score.sh` with this sear): PASS (BTOP = ssearch36 SW score for all 1,050 hits; raw 102
      loci, bits 104, as before). Bands on the chromosome: e.g. e1-1 55.59-61.59 bits, e2-1 50.06-56.06.
    - Identity: every run gave the same BED files as full raw scoring (`sear_rawtime/raw3k_1` at 3 kb, `raw1k_1` at 1 kb):
      0 of 8 differ in all 8 band runs, also with a narrow band of 0.5 bit. Bits-mode runs equal the main run (0 of 8).
    - Time at 3 kb, 3 rounds (load about 60 from other users):

      | mode | wall s | mean CPU s (user+sys) |
      |---|---|---|
      | bits | 278, 273, 272 | 3,532 |
      | raw, band 3 | 344, 279, 279 | 3,663 |
      | raw, full | 349, 343, 342 | 3,619 |

    - In rounds 2 and 3 the band removes almost all of the raw-mode cost (279 s against 272-273 s in bits mode). Round 1
      took as long as full raw scoring (344 s, with higher CPU, 3,950 s user). I could not explain round 1 from the logs.
    - **Fresh recheck** (independent agent reading the code, 2026-12-13): the filter is as described; it is exact as long as
      every genome hit has |bits - (a raw + b)| below the band. It also found no guard on the fitted slope a; added in
      f632072 (band off unless 0.3 < a < 0.6; toy PASS, same 102 / 104 loci).
    - **Is the deviation below 3 bits, also in short windows?** Measured directly (therioserver
      `/home/toki/tmp/sear_devchk/`, `q_*.dev.tsv`): 9,096 chromosome windows, a third kept at 3,000 bp and the rest cut to
      random lengths 60-3,000 bp, searched with `-m 8CB -E 10`; the line fitted on the full windows is
      bits = 0.45875-0.45877 raw + 3.12-3.24 for e1-1, e2-1 and e2-4long. Largest deviation from it:

      | window length | e1-1 | e2-1 | e2-4long |
      |---|---|---|---|
      | 3,000 | -0.05..0.06 | -0.05..0.05 | -0.05..0.05 |
      | 1,000-2,999 | -0.06..0.06 | -0.05..0.05 | -0.05..0.06 |
      | 300-999 | -0.06..0.08 | -0.05..0.09 | -0.04..0.12 |
      | 60-299 | -0.01..0.41 | 0.00..0.45 | 0.00..0.52 |

      So the worst case (0.52 bit, windows under 300 bp at sequence ends) is about 6 times smaller than the band. The
      band in sear is fitted on shuffled hits instead; for e1-1 its centre (58.59 bits) is 0.11 bit from the genome line at
      the same raw cut.

**Cut rules compared, raw score** (owner 2026-12-13: "yes, run the cut rule comparison on the chromosome"; therioserver
`/home/toki/tmp/sear_cutrules/cutrules.log`, cuts in `cuts.tsv`).
- **Design:** chromosome NC_080169.1, 8 queries.
  - Cuts are computed the way sear computes them: same sampling, `tools/shuffle_cut.py`, raw scores from BTOP.
  - Replicates: 4 file orders (the original plus the block orders 31524, 54321 and 25143 of test 3) at seed 1, and the
    original order at seeds 2-5.
  - Rules:
    - part1_2k (current): the first 2,000 windows of part 1;
    - spread_2k: 2,000 windows spread over the whole genome;
    - spread_10k: 10,000 windows spread over the whole genome;
    - spread_2k_med5: the median of seeds 1-5, per order (4 replicates);
    - fixedE: the lowest raw score with E <= 1e-10 against 3-kb windows in a 25,000-window library; no shuffled sample.
  - Loci at each cut are counted by filtering one search run at 46 bits. Null windows and planted copies are counted from
    the hit files of tests 1 and 2.
- **Control:** part1_2k on the original order at seed 1 equals sear's own raw cut for 8 of 8 queries.
- **Results** (bits = raw cut converted with a least-squares fit to the 3-kb calibration, 0.4588 bit per raw unit):

  | rule | cut range over replicates, bits | loci change between lowest and highest cut | sh3k null windows >= median cut |
  |---|---|---|---|
  | part1_2k | 2.3-6.0 | e1-1 15.2 %, e1-3 7.6 %, e1-2 4.9 %, e2 queries <= 0.2 % | 26-88 |
  | spread_2k | 1.8-5.5 | e1-1 9.1 %, e1-2 7.4 %, e1-3 6.4 % | 26-75 |
  | spread_10k | 1.4-3.7 | e1-1 15.2 %, e1-2 6.4 %, e1-3 3.8 % | 26-88 |
  | spread_2k_med5 | 0-3.2 | e1-1 14.1 %, e1-3 3.8 % | 26-75 |
  | fixedE | none (one value, 68.0-69.2) | none | 0-23 |

  - fixedE is much stricter than the fitted cuts. e1-1 keeps 10,299 loci (about 12,400-14,600 with the fitted cuts),
    e1-2 14,817 (18,600-20,100) and e1-3 11,670 (14,300-15,500). The e2 queries lose about 0.5 %.
  - Planted recall is the same under every rule: 1,248/1,249 full-length copies at <= 30 % divergence for e1-1 and
    1,202/1,204 for e2-1. At 30-40 % divergence, 288/360 and 337/393 are found; there the 65 % identity gate decides, not the
    cut. So this test cannot rank the rules.
- **Why sampling more does not steady the cut:** `shuffle_cut.py` sets beta = (q95 - q80) / 1.47 and the cut =
  q80 - 1.5 beta + beta ln(nlib/2). With nlib = 3,184 that is cut = q80 + 3.99 (q95 - q80).
  - q80 and q95 are single sorted scores, and raw scores are whole numbers. So one unit up in q95 moves the cut 4 units
    (1.8 bits), and one unit up in q80 moves it 3 down.
  - All e1-1 cuts are 120.9 plus such steps: 121.9, 123.9, 124.9, 127.9, 128.9.
  - With 10,000 windows q95 still flips between neighbouring whole numbers, so the range stays (e1-1 3.7 bits).
  - Bits mode has the same coarseness, in steps of 0.46 bit times 4. This is probably also most of the 2-6 bit moves
    with file order in test 3.
- **Conclusion:** none of the sampling rules gives a stable cut. A fixed E cut is stable but discards 15-27 % of the
  loci of the e1 queries. The test of smoother fits below shows that both causes matter: the estimator's coarseness, and
  the sampling noise of 2,000 windows.

**Smoother cut fits** (owner 2026-12-13: "yes, test the smoother cut fit on the chromosome"; therioserver
`/home/toki/tmp/sear_cutrules/smooth/smoothfit.log`, fit code `fit.awk` beside it).
- **Fits**, all on the best raw score per shuffled window, as `shuffle_cut.py` reads it:
  - A: sear's current fit, from the 80 % and 95 % points;
  - B: a least-squares line through the top 20 % on the Gumbel scale;
  - C: maximum likelihood, with the top 20 % observed and the other windows counted as lower without their scores.
  - The cut is mu + beta ln(nlib/2) in each case.
- **Controls:**
  - Simulated Gumbel scores (mu 80, beta 6, whole numbers, true cut 124.2 raw): all three fits centre on the true cut.
    The spread over 5 seeds was:

    | fit | 2,000 windows | 10,000 windows |
    |---|---|---|
    | A | 6.9 raw | 3.9 raw |
    | B | 4.0 raw | 1.5 raw |
    | C | 6.7 raw | 2.6 raw |

  - The same 5 seeds gave identical numbers under gawk and the server's mawk.
  - On the chromosome, fit A reproduces all 288 replicate cuts of the cut-rule comparison (0 differ).
- **Chromosome, the same replicates as above:** mean cut range over 8 queries, bits.

  | rule | A (current) | B (least squares) | C (max. likelihood) |
  |---|---|---|---|
  | part1_2k (current sample) | 3.75 | 3.62 | 3.27 |
  | spread_2k | 3.02 | 3.10 | 2.41 |
  | spread_10k | 2.46 | **1.66** | 2.19 |
  | spread_2k_med5 (4 replicates only) | 1.21 | 1.14 | 1.28 |

  - With 2,000 windows the smoother fits barely help: sampling noise is as large as the estimator's steps.
  - With 10,000 windows, B is the steadiest single-sample rule. Its loci change between the lowest and highest cut is:

    | query | B, spread_10k | A, part1_2k (now) |
    |---|---|---|
    | e1-1 | 2.1 % | 15.2 % |
    | e1-2 | 3.9 % | 4.9 % |
    | e1-3 | 3.8 % | 7.6 % |
    | e2 queries | <= 0.1 % | <= 0.2 % |

    The e2 queries keep ranges of 1.4-2.8 bits, but there the loci barely change.
  - The median cut moves by less than about 1 bit between fits, so the smoother fits do not shift the cut's level. The
    null windows above the median cut are similar too (sh3k 26-88 windows for all fits).
  - The median of 5 seeds is about as steady as B with 10,000 windows, but has only 4 replicates here and needs 5 searches.
- **Conclusion:** the steadiest single-sample rule tested is the least-squares fit on 10,000 windows spread over the
  genome. It halves the mean cut range (3.75 to 1.66 bits) and cuts the worst loci change from 15 % to 4 %. Some spread
  remains (about 1.7 bits). Adopting it changes results: owner's decision.
- **Fresh recheck of the least-squares fit** (independent agent, 2026-12-13; local notes
  `scratchpad/recheck/lsfit.md`): the `ls` code in `tools/shuffle_cut.py` matches a correct least-squares Gumbel fit (score
  on reduced variate, plotting position (r - 0.5)/n, top 20 %). On simulated scores rounded to 0.1 (not whole numbers)
  both fits are unbiased and `ls` is only about 4 % less spread, so its gain comes from whole-number raw scores, where
  the quantile fit jumps in steps. **Weak point:** with 1 % of the shuffled windows scoring 30 units too high, the `ls`
  cut rises by 7.3 against 4.8 for the quantile fit, because those windows fall inside its top-20 % fit range. Shuffled
  windows with unusually high scores (e.g. low-complexity sequence) would raise an `ls` cut more.

**New default cut, chromosome test** (owner 2026-12-13: "yes, implement the least-squares fit on 10,000 spread windows";
therioserver `/home/toki/tmp/sear_fit/fittest.log`; defaults now SEAR_CUT_SAMPLE=spread, SHUFFLE_N=10000, SEAR_CUT_FIT=ls;
the old cut: `SEAR_CUT_SAMPLE=part1 SHUFFLE_N=2000 SEAR_CUT_FIT=quantile`).
- Checks: toy raw-score test PASS; pytest 1 passed; old settings in bits mode give the main run's BED files (0 of 8
  differ); every new raw cut equals fit B of the smooth-fit test (e.g. e1-1 124.66).
- Loci, new against old cut (one replicate of the old cut, so the level differences are partly its noise):

  | query | old bits cut, loci | new bits cut, loci (lost / extra) |
  |---|---|---|
  | e1-1 | 59.0, 14,095 | 60.4, 13,288 (807 / 0) |
  | e1-2 | 57.7, 19,572 | 57.9, 19,379 (197 / 0) |
  | e1-3 | 59.7, 14,465 | 59.0, 14,663 (0 / 199) |
  | e2-1 | 53.3, 56,592 | 55.3, 56,575 (22 / 0) |
  | e2-3longA | 68.4, 34,488 | 66.3, 34,492 (0 / 5) |
  | e2-3longB | 62.1, 11,552 | 60.9, 11,553 (0 / 1) |
  | e2-4 | 54.0, 53,866 | 55.0, 53,858 (9 / 0) |
  | e2-4long | 58.2, 17,999 | 58.0, 17,999 (0 / 0) |

  Merged loci: 75,878 of 76,079 main loci kept (99.74 %); 75,891 of 76,006 new loci in the main run.
- Time: 357 s (bits) and 366 s (raw) against 275 s: about 10 s per query to search 10,000 shuffled windows instead of
  2,000. This cost does not grow with the genome, so it is small on a whole genome.
- Caveat: the least-squares fit is less robust to a few high-scoring shuffled windows (recheck above).

**N in the genome** (owner 2026-12-13: "test N handling in the shuffle and across gaps"; therioserver
`/home/toki/tmp/sear_ntest_run/ntest.log`, `ntest2.log`; toy `/home/toki/tmp/sear_ntoy3/`).
- **How ssearch36 scores N:** N against any base, N against N and lowercase n all score -1; R or Y against a matching
  base +2 (toys against a 200-bp perfect match, SW 1000: two Ns 988, two R/Y 994). sear's raw scorer counted N pairs as
  mismatches (-4): 5 single Ns gave raw 766 against SW 781, a 20-N block 640 against 700. Fixed in 8bd45d1 (N pairs -1),
  with `tests/test_sear_raw_n.sh` (old scorer FAILS, fixed PASSES: 22 of 22 HSPs equal, 8 with N; the existing raw-score
  test still PASSES). Limit: BTOP shows N:N columns as identities, so a query that itself carries N is scored +5 there
  instead of -1; sear now warns in raw mode when the query has N. Bits mode is not affected.
- **Across gaps (toy):** an N run inserted into a 200-bp copy is aligned as gap columns in one HSP for 10, 50 and 100 N
  (span 210-300, identity unchanged at 89 % because gaps are not counted). A 500-N run splits the copy into two HSPs
  of 100 query bases each, and neither passes the 0.8 L length rule. A 100-N run 40 bases into the copy leaves a 160-bp
  piece that passes. An N run next to a copy changes nothing.
- **Real chromosome:** letters are only A, C, G, T and N (0 other codes, so R/Y scoring does not arise here). 364 N runs, 1,093,663 bp, none shorter than 10 bp, longest 384,716 bp. None of the main run's
  loci overlap an N run; 2-19 loci per query lie within 50 bp of one.
- **Shuffle:** 38 of the first 2,000 windows of part 1 contain N (69,818 N); `shuffle()` scatters them through the
  window. Control: the current library reproduces sear's logged cuts for 8 of 8 queries. One-seed cuts with N-free
  windows or with Ns kept in place moved by -3.5 to +3.1 bits, as much as the seed noise. With 5 seeds per library
  (`ntest2.log`, `cuts.tsv` in `/home/toki/tmp/sear_ntest2/`), the mean cut with N-free windows or Ns kept in place differs
  from the current library by -0.46 to +0.82 bits (least-squares fit) and -1.12 to +1.44 bits (quantile fit), with no
  common direction across the 8 queries, while each library's 5 seeds span about 1-2.5 bits. So the scattered Ns do not
  shift the cut measurably on this chromosome (0.86 % N).

**The `-E 1e-6` output cap does not cut into the hits above the cut** (ChatGPT's concern, 2026-12-13; therioserver
`/home/toki/tmp/sear_ecap/ecap2.sh`): part 1 (3,184 windows) searched with `-E 1` for all 8 queries. E = 1e-6 lies at
50.5-51.7 bits, below every cut (53.3-68.4); 0 hits at or above the cut have E > 1e-6. Smallest margin e2-1, 2.4 bits.
The calibration search has no `-E` (`-b "=N" -d 0`). Not yet measured on a whole genome (larger parts move both the cut
and the cap).

**Thread count does not change the output** (owner 2026-12-13: "test thread count determinism"; therioserver
`/home/toki/tmp/sear_threads/thr.sh`, log `thr.log`; sear at db6f0f2, chromosome NC_080169.1, 8 queries). Each run was
compared file by file (24 files: BED, copies, cut) with a 16-thread run:

| threads | wall time | load | files differing from 16 threads |
|---|---|---|---|
| 4 | 1,033 s | 75 | 0 of 24 |
| 8 | 624 s | 67 | 0 of 24 |
| 16 (repeat) | 373 s (first run 400 s) | 59 (77) | 0 of 24 |
| 32 | 303 s | 82 | 0 of 24 |
| 1 (one query, q_e2-3longB) | 729 s | 64 | 0 of 3; cut 60.9 bits in both |

Cut lines were the same in every run. Times are one run each with other users' jobs at load 59-82 of 128 cores.

**Identity counting gap columns** (owner 2026-12-13: "count gaps in the identity filter, test how loci change";
therioserver `/home/toki/tmp/sear_idgaps/igtest.log`; scratch copy `sear_ig` with SEAR_ID_GAPS=1: identity = 100 M /
(M + X + G) from BTOP, in the 65 % filter and the output column; old cut settings so that the control equals main).
- Control (gaps not counted) = main run: 0 of 8 BED files differ.

  | query | L | loci main | loci, gaps counted | lost / extra | lost loci by main identity 65-70 / 70-75 / 75-80 / >= 80 |
  |---|---|---|---|---|---|
  | e1-1 | 159 | 14,095 | 5,716 | 8,378 / 0 | 3,447 / 3,371 / 1,414 / 146 |
  | e1-2 | 175 | 19,572 | 5,020 | 14,556 / 0 | 4,207 / 5,294 / 3,683 / 1,372 |
  | e1-3 | 142 | 14,465 | 6,851 | 7,625 / 0 | 3,268 / 3,088 / 1,088 / 181 |
  | e2-1 | 196 | 56,592 | 52,254 | 4,341 / 0 | 1,715 / 1,502 / 948 / 176 |
  | e2-3longA | 276 | 34,488 | 28,695 | 5,796 / 0 | 3,083 / 2,529 / 156 / 28 |
  | e2-3longB | 349 | 11,552 | 8,995 | 2,559 / 0 | 759 / 821 / 790 / 189 |
  | e2-4 | 197 | 53,866 | 49,321 | 4,544 / 0 | 1,451 / 1,943 / 939 / 211 |
  | e2-4long | 281 | 17,999 | 14,052 | 3,959 / 0 | 933 / 1,316 / 809 / 901 |

- Merged loci of all queries: 76,079 -> 59,023 kept (77.6 %), 17,056 lost. The kept loci drop by 5.1-10.9 identity
  points on average when gaps are counted.
- So the gap rule decides about a fifth of all loci and half to three quarters of the e1 loci (old copies with indels).
  Which rule is right needs a false-locus control (e.g. a reversed, not complemented, chromosome) and a look at lost
  copies. Result changes: owner's decision.
- **Reversed-chromosome control** (owner 2026-12-13: "yes, run the reversed-chromosome control"; therioserver
  `/home/toki/tmp/sear_revctl/rev.log`): NC_080169.1 reversed but not complemented (same length, 0.86 % N; composition and
  simple repeats kept, SINE homology destroyed on both strands), same sear_ig and settings. Cuts on the reversed
  chromosome are within -1.5 to +2.1 bits of the real ones (e1-1 and e1-2 identical).

  | query | real loci: gaps not counted / counted / lost | reversed loci: gaps not counted / counted |
  |---|---|---|
  | e1-1 | 14,095 / 5,716 / 8,379 | 24 / 0 |
  | e1-2 | 19,572 / 5,020 / 14,552 | 31 / 0 |
  | e1-3 | 14,465 / 6,851 / 7,614 | 32 / 0 |
  | e2-1 | 56,592 / 52,254 / 4,338 | 73 / 1 |
  | e2-3longA | 34,488 / 28,695 / 5,793 | 3 / 0 |
  | e2-3longB | 11,552 / 8,995 / 2,557 | 0 / 0 |
  | e2-4 | 53,866 / 49,321 / 4,545 | 68 / 3 |
  | e2-4long | 17,999 / 14,052 / 3,947 | 0 / 0 |

  - Merged over queries: 224 reversed loci with the current rule (0.3 % of the 76,079 real loci), 4 when gaps are counted.
    The reversed loci sit at 65-75 % identity (227 of 231 per-query loci below 75 %).
  - So the current rule (gaps not counted) admits about 0.3 % chance loci, and the 17,056 loci that counting gaps would
    remove are almost all (about 99 %) more than chance matches. [Recommendation, owner's decision] keep the current
    rule, and make sear independent of the ssearch36 build's identity convention.
  - Limit: this control measures chance alignments only; it cannot tell a real copy of this family from a copy of a
    related family.
- Practical consequence: an ssearch36 build that counts gaps (as source 36.3.8j1 does by default, below) would silently
  remove these loci from every sear run.

**Identity column depends on the ssearch36 version.** The server's ssearch36 (sinederella env) prints identity =
100 M / (M + X), without gap columns, and alignment length = M + X + G: toy with a 6-bp deletion and 4 mismatches gives
96.49 (= 110/114) and length 120 (therioserver `/home/toki/tmp/sear_idtoy/`). The fasta36 source 36.3.8j1
(`C:\work\zooinformatics_course_internal\src\fasta36\src\mshowbest.c` 606, 662) prints nident / lc with gap columns
counted, unless `-XG` (`initfa.c` 1378). FASTA36 `doc/readme.v36`, entry of 6 Dec 2024: the author switched the tabular identity to count gaps "as BLAST does", having thought BLAST did not; the 2017 release 36.3.8g on the server predates it. So an ssearch36 update can change what the 65 % identity filter keeps; check this toy after any update.

**sear computes its own identity** (owner 2026-12-13: "yes, make sear compute its own identity"). `SEAR_IDENTITY=own`
(default) reads the BTOP string (`-m 8CB`) and prints 100 M / (M + X), gap columns and columns with N left out, so the
65 % filter no longer depends on the ssearch36 build; `SEAR_IDENTITY=ssearch` uses ssearch36's column. ssearch36 36.3.8g
computes the ratio in single precision (`mshowalign2.c` calc_fpercent_id: `(float)M / (float)T`, then `100 * f`), which
decides exact ties (101/160 prints 63.13, 99/160 prints 61.87); sear's `fr()` rounds the same way. Checks (therioserver
`/home/toki/tmp/sear_ownid/oid.sh`, `oid2.sh`, logs beside them):

| check | result |
|---|---|
| every hit of part 1 for the 8 queries, own vs ssearch36 column | 0 differences in 247,242 hits (208,875 with gaps) |
| same with mawk (e1-2, e2-4long) | 0 differences in 64,247 hits |
| `fr()` against Python float32, every M/T with T up to 600 | identical for 180,900 pairs (gawk and mawk) |
| N toys (N in windows; N in the query) | 0 differences in 481 and 470 hits |
| chromosome NC_080169.1, own vs ssearch identity, bits mode | 0 of 24 files differ |
| same in raw mode | 0 of 24 files differ |
| `tests/test_sear_identity.sh` (fixed BTOP strings + toy search) | PASS with gawk and mawk; FAIL on the old sear |

Time on the chromosome, one run each at load about 60 of 128: own 409 s, ssearch column 358 s (+51 s, 14 %); raw mode with
own identity 415 s. The cost is the BTOP output and its parsing; raw mode already paid it.

## Tests 1-3 of the testing plan (chromosome NC_080169.1, 127.4 Mb, main geometry)

Plan: knowlege `methods/exact-repeat-masking/sine_prefilter/agent_report_sear_testing_practices.md`; owner 2026-12-13:
"yes, run tests 1-3 on the chromosome". Log: `/home/toki/tmp/sear_tests/t123.log`.
- **sear used:** branch 6cb69c0 at defaults, identical to main.
- **Scratch copy for test 1:** an instrumented copy also logs the cut fit and every ssearch36 line. At default settings its
  output equals main's on the contig (24 of 24 files).
- **Toy run first:** the same script ran end to end on the 2.3-Mb contig before the chromosome run.

**Test 1, genomes with no real copies.** Windows above the cut are counted from an E <= 100 rerun. The prediction is the
cut's own Gumbel fit: about 40 windows per query (2 per part x 20 parts). "Accepted" means loci that pass every sear filter.

| genome | windows >= cut, 8 queries pooled | predicted | accepted loci |
|---|---|---|---|
| shuffled in 3-kb blocks (control: like the cut's own shuffled windows) | 451 | 318 | 18 |
| reversed, not complemented | 151,246 | 318 | 231 |
| shuffled in 20-bp blocks | 101,373 | 318 | 9,673 |

- **Control:** within 1.5x of the prediction pooled, but e2-4 is 133 against 40. The cut does what it was built for on
  uniformly shuffled sequence.
- **Reversed genome:** ssearch36 reports hundreds of times more windows above the cut than predicted, but the identity
  and length filters remove almost all of them: 231 loci remain, about 0.3 % of the 76,000 real loci of the chromosome.
  - 51 of the 231 lie where a real copy lies (reversed copies).
  - None is simple sequence: no base at 50 % or more, no homopolymer of 15 bp or longer.
  - So the cut alone does not hold against sequence of real genomic composition; the filters behind it do.
- **20-bp shuffle:** this is not a null for SINEs. 9,523 of the 9,673 accepted loci (98 %) sit where a real copy sits,
  so a copy whose bases are permuted within 20-bp blocks still passes sear's filters (e2-3longA: 5,649 of its 34,488
  copies). It shows how lenient the identity and length filters are on sequence with the right local composition. Such
  sequence does not occur in a real genome.

**Test 2, planted copies** (`simulate.py`, seed 1): 1,978 copies of e1-1 and of e2-1 planted into the chromosome,
substitution divergence 0-40 % plus indels, 20 % of copies 5'-truncated.
- **Recall of full-length copies:**
  - e1-1: 100 % up to 25 % divergence, 211/212 at 25-30 %, 162/166 at 30-35 %, 131/199 at 35-40 %.
  - e2-1: 100 % up to 25 %, 197/198, 184/189, 158/209.
  - Passes the proposed bar of >= 0.98 up to 15 % divergence, and holds to 30 %.
- **Misses by filter:** at 35-40 % mostly the 65 % identity rule (e1-1 57, e2-1 39), then the length rule (16, 18), which
  is how sear is designed. Truncated copies (up to 20 %) lose a few more to the length rule (e2-1 2 of 17 at 5-10 %).
- **Four misses passed every per-hit filter** (copy56 and copy1647 of e1-1, copy512 and copy1924 of e2-1): the locus
  sear reports overlaps the planted copy but extends 90-100 bp into the flank, so the 50 % reciprocal-overlap match
  fails. The cause, possibly a real copy next to the insertion site, was not checked.

**Test 3, piece order.** The chromosome was cut into 5 pieces and written in 4 orders. Order 12345 is the control; it
agrees with the uncut chromosome at Jaccard 0.998.
- **Default cut sample (part 1):**
  - The cut moves by up to 3.6 bits with the order (e1-1 59.0 to 62.6; e2-1 53.3 to 59.0).
  - e1-1 loci change from 14,098 to 12,188 (13.5 %); e1-3 from 14,280 to 15,447.
  - Merged loci of all queries: Jaccard 0.992-0.996 against the original order.
- **Spread sample:** the cut still moves by up to 5.6 bits (e2-3longA 66.4 to 72.0), and e1-1 still changes by 6 % of
  its loci. Merged loci: Jaccard 0.995-0.998.
- **So:** the result of a query near its cut depends on the order of the sequences in the genome file. Spreading the
  sample does not cure it, which agrees with the 10,000-window test above: the fit itself is noisy.

**What tests 1-3 say together:**
- Copies are found reliably up to about 30 % divergence (test 2).
- On sequence of real composition the cut lets through far more windows than its fit predicts. The identity and length
  filters do the real work, and they leave few false loci on a reversed genome (about 0.3 %; test 1).
- The per-query cut is not reproducible: it changes by 2-6 bits with file order or sample. This moves 5-13 % of the loci
  of the low-scoring queries (e1-1, e1-3) (test 3). The windows those loci add are far more than the ~40 expected false
  ones per query (test 1 control), so most of them are real old copies. A cut set higher by sampling chance loses real
  copies. How the cut should be set is the owner's decision.

## Window parts in RAM (`SEAR_PARTS_DIR`, commit 6cb69c0)

Asked by the owner on 2026-12-13: "write the RAM option into the branch". The background is in knowlege
`methods/exact-repeat-masking/sine_prefilter/agent_report_sear_no_preprocessing.md`. No way was found to feed ssearch36
the windows without writing them, and writing them costs about 7 s and 4 GB of disk for the hedgehog.

- **Unset (default):** the 20 parts are written to disk in the run folder, as before.
- **`SEAR_PARTS_DIR=/dev/shm` (or any folder):**
  - sear checks that the folder is writable and has room: bank size x `SEAR_WIN`/`SEAR_STEP` x 1.1. If not, it stops
    with a message.
  - The parts go to a private `sear_parts.XXXXXX` folder there and are linked into the run folder under the usual
    names, so every later step reads them unchanged.
  - The folder is named in `<bank>.2k.ramdir`. It is removed wherever the parts are removed: at the end of sear without
    `-k`, before a rebuild, and by the cleanup lines of `step1_search_extract.sh`, `SINEderella` and
    `benchmark_sear.sh`.
  - If the RAM folder is gone (reboot) while the links remain, the reuse check fails and the parts are rebuilt.

Test on therioserver contig NW_026647136.1, 8 queries, against main's output (`/home/toki/tmp/sear_winsz/ram_test.log`):

| test | result |
|---|---|
| defaults | 24 of 24 files identical to main |
| parts in /dev/shm, normal run | 24 of 24 identical; /dev/shm empty afterwards |
| parts in /dev/shm with `-k` (as step 1 calls it) | parts built once, reused by 7 queries; 24 of 24 identical; step 1's cleanup line empties /dev/shm |
| RAM folder deleted under kept links (20 dangling links) | parts rebuilt; 24 of 24 identical |
| folder not writable (`/proc`) | stops, exit 1, with a message |

**Time on the whole hedgehog genome** (owner 2026-12-13: "measure the RAM time gain on the whole hedgehog genome";
`/home/toki/tmp/sear_ramtime/ram_time.log`). The test ran 48 threads with one consensus (e1-1), parts on disk (the disk of
/home/toki/sine_runs) against parts in /dev/shm, modes alternating. It started after my other tests had ended; other
users kept the load at 60-78 of 128 cores.

| step | disk | RAM |
|---|---|---|
| building the 20 parts and the cut (3 rounds) | 17.5, 17.2, 17.0 s | 18.3, 17.1, 17.1 s |
| one full search with the parts built (2 rounds) | 196.4, 198.6 s | 198.0, 197.6 s |

- **Hits:** identical in all four searches (269,081 each).
- **The parts:** 3.9 GB, on disk or in /dev/shm; /dev/shm was empty afterwards.
- **So:** RAM parts save 3.9 GB of disk for the duration of a run and no time. The server has 440 GB of file cache, so the
  parts written to disk are read from memory anyway.

**Server test folders deleted** (owner 2026-12-13: "yes, delete them"): every `/home/toki/tmp/sear_*` folder of these
tests and the clones `/home/toki/SINEderella_winsz_db6f0f2`, `_7c6f025` on therioserver were removed. The server paths
named above no longer exist; the numbers in this document are the record, and each test can be rerun from its script.

**Owner decisions 2026-12-13:** "keep the least-squares cut, accept the 14 % slowdown". The least-squares cut on 10,000
spread windows stays the default (db6f0f2) despite its weaker robustness to contamination (+7.3 vs +4.8 bits with 1 %
planted copies); sear's own identity stays the default (24c3647). Open question from the owner: whether to have an agent
find how to avoid the slowdown, possibly by patching ssearch36.

**Where the identity time goes** (owner 2026-12-13: "yes, run the timing check"; therioserver
`/home/toki/tmp/sear_idtime/itm.sh`, log `itm.log`). Part 1 of NC_080169.1 (3,184 windows), 8 queries, 16 threads,
load 48-58 of 128, 3 rounds each:

| step | without own identity | with own identity |
|---|---|---|
| ssearch36, `-m 8C` vs `-m 8CB` (all 8 queries) | 10.57-10.82 s | 10.67-10.90 s |
| output size | 4.8 MB | 10.8 MB (51,970 rows both) |
| awk, gawk 5.4.1 (the sinederella env's `awk`) | 0.05 s | 2.78-2.79 s |
| awk, mawk 1.3.4 | 0.04 s | 0.60-0.64 s |

- ssearch36 costs nothing extra for the BTOP string (about 1 %, within the spread).
- The cost is sear's `ident()` in gawk: about 54 microseconds per row, 4.6 times slower than mawk. The awk reads
  ssearch36's output after each part's search ends, so 20 parts x about 2.8 s is about 56 s, which matches the +51 s
  measured on the whole chromosome.
- Rows here are all hits with E <= 1e-6; sear computes identity only for hits above the cut, so this is an upper bound.
- Identity was the same on every row for gawk and mawk.

**Faster identity function** (owner 2026-12-13: "yes, make the identity function faster"; therioserver
`/home/toki/tmp/sear_idtime/v2t.sh`, `fast.sh`, logs `fast.log`). `ident()` now takes the query and window spans of the
hit: matches = (query span + window span + gap characters) / 2 - letter pairs, with no regex split; if that is not a
whole non-negative number it falls back to summing the BTOP digits; each (matches, mismatches) value is computed once.

| check | result |
|---|---|
| 51,970 rows of window part 1 (8 queries), new vs old function | identical, gawk and mawk; span arithmetic equals the BTOP digit sum on all rows |
| 200,000 random BTOP strings (122,753 with N, 161,315 with gaps) | identical, gawk and mawk |
| time on part 1, 3 rounds | gawk 2.74 -> 0.87-0.91 s; mawk 0.60 -> 0.20-0.21 s |
| tests identity (now calls both forms), raw_n, raw_score | PASS with gawk and mawk |
| chromosome, current vs new sear, two runs each, alternating | 0 of 24 files differ (new1, new2 and cur2 against cur1) |
| chromosome time, load 59-61 | current 399 and 400 s; new 367 and 368 s |

**Second session's claims, rerun here** (owner 2026-12-13; private repo Toki-bio/sear-speed-handoff, `main_session/CHECKS.md`;
therioserver `/home/toki/tmp/handoff_check/`). A second, independent Claude reported, and this session reran on
therioserver at 16 threads, with agreement on all six:
- `run_reference.sh` (sear of `main`) reproduces the 76,079 reference loci exactly; 271 s.
- a whole-chromosome Smith-Waterman score scan in C, then ssearch36 on short regions only ("fastsear", first settings):
  76,072 of 76,079 reference loci, 76,101 loci in all, 207 s against 273 s for sear on the same machine (one run each).
- **sear's `-E 1e-6` leaves out secondary alignments (ssearch36 repeat alignments) that pass the cut:** first 3 Mb,
  part 14, query e1-2: an alignment of 65.22 %, 45.9 bits, E 6.1e-7 is absent with `-E 1e-6` and present with
  `-E "1e-6 1e-6"` (337 vs 414 rows on that part). The `-E` cap test above looked at first alignments only. How many
  loci this loses on the whole chromosome is not measured.
- bits of one alignment: 48.6 against a 2,210-bp sequence, 48.7 against the same padded to 3,000 bp or a 400-bp piece.

**Whole chromosome: `-E "1e-6 1e-6"` changes nothing with the branch cut, adds 6 loci with main's cut** (2026-12-13, autonomous follow-up of the second session's F4;
therioserver `/home/toki/tmp/handoff_check/e2.sh`, log `e2.log`). With one `-E` value ssearch36 limits repeat
(secondary) alignments by e_cut_r = e_cut/10 (`doc/fasta36.1` line 203). In the source (36.3.8j1 `comp_lib9.c`
1535-1545) e_cut_r works twice: a window gets further alignments only if its best alignment has E <= e_cut_r, and
then only down to the score at E = e_cut_r. Which of the two removed a given locus was not tested.
sear 5ead22b against the same sear with `-E "1e-6 1e-6"` in both genome-search lines, NC_080169.1, 8 queries,
16 threads: 0 of 24 output files differ (BED, copies, raw hits: e.g. e2-1 89,655 raw hits in both); 76,006 merged
loci in both; 368 s vs 379 s. The F4 case was on a 3-Mb piece, where the cut for e1-2 was 43.2 bits; on the whole
chromosome the branch cuts of e2-1 and e2-4 are 55.3 and 55.0 bits (read from `e2.sh` logs).
With main's cut (the second session's F8, rerun here: `/home/toki/tmp/handoff_check/f78.sh`): main's sear with
`-E "1e-6 1e-6"` against main's reference run, whole chromosome: e2-1 (cut 53.3) 56,592 -> 56,602 loci, e2-4 (cut 54.0)
53,866 -> 53,869, the other 6 queries unchanged; merged loci 76,079 -> 76,083, 6 of them not touching any old locus,
and all 6 are among the second session's fastsear loci that are not in the reference. Not measured on a whole genome.

**Default changed to `-E "1e-6 1e-6"`** (owner 2026-12-13: "change sear's default if plausible"; commit below). Test on
the first 3 Mb of NC_080169.1 (therioserver `/home/toki/tmp/handoff_check/e3.sh`), full sear, 8 queries, three settings:

| query | cut (bits) | loci `-E 1e-6` (old) | `-E "1e-6 1e-6"` | `-E "10 10"` |
|---|---|---|---|---|
| e1-1 | 47.0 | 753 | 780 | 780 |
| e1-2 | 46.5 | 708 | 716 | 716 |
| e1-3 | 45.7 | 574 | 605 | 605 |
| e2-1, e2-4, e2-4long, e2-3longA, e2-3longB | 48.6-53.2 | same in all three | | |

- `"1e-6 1e-6"` and `"10 10"`: 0 of 24 files differ on the 3-Mb piece. Whole chromosome with the branch cut: `"1e-6 1e-6"` changes none of the
  24 files, 379 s vs 368 s (one run each); with main's cut it adds 6 merged loci (section above).
- So the old default lost 27, 8 and 30 loci of three queries on a 3-Mb input. Inputs smaller than 3 Mb were not tested;
  the first-alignment limit `1e-6` itself was not seen to cut anything at 3 Mb.
- sear's tests (identity, query_path, raw_n, raw_score) PASS with gawk and mawk.

## Option -s: the N best loci in both modes (2026-12-14, owner's decision)

Found by the session reviewing LINE_walker (which calls `sear -s 200`): in ssearch36 mode `-s N` stopped after the first
part file at which the hits reached N and returned every hit of the parts searched so far, in part order, not the best N;
in minimap2 mode it kept the N loci with the highest score. The owner chose one meaning: `-s N` now keeps the N loci with
the highest bit score after the whole genome is searched, in both modes (one block after the mode selection). The old
early stop is kept as `--first N` (ssearch36 mode only). The `head` in that block was replaced by awk (pipefail).

Test, therioserver `/home/toki/tmp/stest/run.sh`, first 3 Mb of NC_080169.1, THREADS=16, old sear = 6f8568b:

| check | e1-1 | e2-3longB |
|---|---|---|
| loci without `-s`, old / new | 780 / 780, files identical | 381 / 381, files identical |
| old `-s 100` | 117 loci ([STOP] at 146 hits) | 85 loci ([STOP] at 109 hits) |
| old `-s 100` = best 100 of the unlimited run? | no | no |
| new `-s 100` = best 100 of the unlimited run (sort by column 7)? | yes, 100 loci | yes, 100 loci |
| new `--first 100` = old `-s 100`? | yes | yes |

minimap2 mode (a 1,500-bp query cut from the same region): old and new identical without `-s` and with `-s 5` (only 1
locus, so this checks that the mode still runs, not the ranking). tests/test_sear_identity, test_sear_raw_score,
test_sear_raw_n, test_sear_query_path: PASS with the new sear. No caller inside SINEderella uses `-s`.

Second test, by the session reviewing LINE_walker (synthetic 20-Mb genome with planted LINE copies, one 200-bp query,
files `C:\work\LINE_walker_review\res\q1b\`, `res\q1c\`, scorer `synth\bed_recall.awk`; recount rerun here 2026-12-14):
planted copies of at least 725 bp found (311 in all; 6 of them copies of one duplicated region):

| run | loci | copies found | duplicated-region copies |
|---|---|---|---|
| old sear, `-s 200` ([STOP] at 208 hits, part 8 of 20) | 151 | 144 of 311 | 1 of 6 |
| new sear, `-s 200` | 200 | 196 of 311 | 6 of 6 |
| new sear, no `-s` | 334 | 311 of 311 | 6 of 6 |

With N below the number of copies the new `-s` drops the most diverged copies (10-15 % divergence: 42 of 148 kept), as
a best-N rule should.

## Faster ssearch36: an exact SIMD pass in sw_walign (2026-12-15, adopted on the owner's "yes")

Agent report: knowlege `methods/exact-repeat-masking/sine_prefilter/agent_report_sear_realign_cost.md`, patch
`ssearch36_sw_fwd_simd.diff` beside it (against FASTA36 tag fasta-v36.3.8g, the version in the sinederella conda env).
Profile (perf, hedgehog part 1): 89-91 % of ssearch36's CPU time is `sw_walign`, a plain scalar query x window pass that
finds where each reported alignment ends (again on the left and right leftovers when it looks for further alignments);
the SIMD score scan is 5-7 %, the traceback (`nw_align`, already limited to a box) 3-5 %. The patch replaces that pass with
an SSE2 16-bit version that returns the same score and the same end cell (checked on every call in a check build).
Agent: sear on chromosome NC_080169.1, 8 queries, 16 threads: 344.3 s -> 155.6 s (mean of two), 24 of 24 files identical.

Independent check (main session, therioserver `/home/toki/tmp/simd_chk/`): fresh export of the tag, the diff applied with
`patch -p1`, built with the conda flags plus `-std=gnu17` (`-DSW_FWD_SIMD`), and an unpatched build beside it; inputs
the agent did not use:

| input | conda binary | own unpatched build | patched build | sear files differing from conda |
|---|---|---|---|---|
| hedgehog contig NW_026647136.1 (2.27 Mb) | 27.1 s | 25.7 s | 18.7 s | 0 of 24 (both builds), 3,851 loci |
| 400 *Galemys* scaffolds (50.9 Mb, 343 below 3 kb) | 137.4 s | 124.9 s | 90.1 s | 0 of 24 (both builds), 3,193 loci |

Raw ssearch36 rows (sorted), Galemys windows, 8 queries, conda vs patched: identical for all 8. Server load 26-43 during the
check; one run each. The gain is smaller on these small inputs (1.5x) than on the chromosome (2.2x) because sear's fixed
costs per query (cut-off fit, windows) weigh more.

Adopted (owner 2026-12-15): the patch is `tools/fasta36_simd/sw_fwd_simd.diff`; `bash tools/fasta36_simd/build.sh` builds
the patched and an unpatched ssearch36 from tag fasta-v36.3.8g and installs `tools/fasta36_simd/bin/ssearch36` (git-ignored)
only if both give identical sorted rows on a planted-copy toy. sear uses `SEAR_SSEARCH` if set, else that binary if built,
else `ssearch36` on PATH, and prints which (`ssearch36: ...`). Test of the repository files (therioserver
`/home/toki/tmp/simd_adopt/`): build 16 s, self-check 889 identical rows; sear on NW_026647136.1, 8 queries, 16 threads:
patched picked up automatically 19 s, `SEAR_SSEARCH`=conda 28 s, 0 of 24 files differ (3,851 loci), and the conda run is
identical to the 14 Dec one; with the binary moved away sear falls back to PATH (bed identical); test_sear_identity,
raw_n, raw_score, query_path PASS with the patched binary.

## The second session's fastsear against the merged sear (2026-12-14)

therioserver `/home/toki/tmp/fs_cmp/`, chromosome NC_080169.1, 8 queries, 16 threads, fastsear (Toki-bio/sear-speed-handoff
`work/fastsear.sh`, `work/scan.c`) given exactly sear's cuts: sear 368 s (76,006 loci), fastsear 132 s (76,011 loci);
75,999 of sear's loci found by fastsear, 76,008 of fastsear's found by sear (80 % coverage rule); per query the counts
differ by 0 to 5. Server load 18-34 during the runs; one run each.

## A standing recall test for sear (2026-12-15)

`tests/test_sear_recall.sh` (about 5 s): a synthetic 3-Mb genome (python random, seed 11) with 516 copies of a random
260-bp element planted at known places: 40 full-length copies at each of 0-35 % substitutions, 20 pairs 300 bp apart,
copies cut to 90 % and 70 % of the query, 60 "weak" copies (20 % substitutions plus 3-12 % single-base insertions and
deletions) and 40 strong + weak pairs 50 bp apart. sear's table (copies found per class, false loci, all loci) must equal
`tests/data/sear_recall_expected.tsv`; any change, up or down, fails, because a change in what sear finds needs the owner's
decision. Current table: all copies found up to 30 %, 33 of 40 at 35 % (identity rule 65), 20 of 20 cut to 90 %, 3 of 20
cut to 70 % (length rule 0.8), all weak copies and pairs, 0 false loci. Checks (therioserver, 2026-12-15): two runs give
identical BED files; the patched and the conda ssearch36 give identical BED files; identity rule 70 instead of 65 makes
the test fail (35 %: 8 of 40, 30 %: 32 of 40).
Limit: every planted copy that passes the identity and length rules scores 137 bits or more, far above the cut (about 50
bits), so the test does not reach the cut region. sear before the `-E "1e-6 1e-6"` change (bae670e^) gives the same
table, because that change matters only for second copies scoring between the cut and E = 1e-7; for a full-length copy of a
260-bp query that passes sear's identity rule I could not make one score that low. That region still needs its own test,
e.g. with short queries.

## ssearch36 that gives no usable scores: sear now stops (2026-12-15)

With ssearch36 36.3.8e (2016; DRAGEN conda env `/staging/conda/envs/bioinfo`) and `-z 3` every row has bit score `inf` and E = 0,
whatever `-E` is; sear then reported 0 loci without an error (found by `tests/test_sear_recall.sh`). Since e450a22 sear searches
one 60-bp sequence against itself at the start and exits 1 unless the bit score is a normal number. Tested: 36.3.8e stops;
36.3.8g (patched) and 36.3.8h (KIT) pass the recall test with identical loci. `build.sh` now also builds with gcc 7.
Installed copies (owner's "yes", 2026-12-15): KIT `/data/V/toki/bin/sear` -> `/data/V/toki/repos/SINEderella/sear` (was
`repos/sear2k/sear`, kept as `bin/sear.pre-20261215`; whole clone before the update: `repos/SINEderella.pre-20261215`, 0ebbaff).
DRAGEN (Biotech2024) `/staging/tmp/SINEderella/sear` -> `/staging/tmp/SINEderella_main/sear` (old file `sear.pre-20261215` beside
it); `/usr/bin/sear` (root, 2026-02-14) untouched, no longer first on PATH. Monsoon: to do, needs the VPN.

## fastsear as a replacement for sear's search: thorough test, not adopted (2026-12-15)

Owner: "for faster option it needs more thorough testing". fastsear (second session: C scan, then ssearch36 on short regions) got sear's
current cut step; both used the patched ssearch36. Limits set before the runs: cuts identical; planted classes within 1 %; at most
0.01 % of sear's loci missed; at least 1.5x faster on chromosome and whole genome; at most 64 GB RAM. Scripts and log: private
repo sear-speed-handoff, `main_session/evidence/fastsear_thorough_2026-12-15/`.

| input (8 hedgehog queries) | sear | fastsear | sear loci | missed by fastsear | extra |
|---|---|---|---|---|---|
| 5 planted genomes, 6,600 copies in 29 classes | 26 s each | 14 s each | - | 0 copies | 0 copies |
| 10,620 *Galemys* scaffolds, 180 Mb, 16 threads | 61 s | 32 s | 7,006 | 6 (0.086 %) | 1 |
| chromosome NC_080169.1, 16 threads, 3 runs each | 120 s | 81 s (1.48x) | 221,807 | 44 (0.020 %) | 29 |
| whole genome, 32 threads, 1 run | 1,692 s | 1,029 s (1.64x) | 5,238,860 | 3,562 (0.068 %) | 936 |

Failed: missed loci on all three real inputs, speed on the chromosome. Passed: cuts, planted classes, whole-genome speed, RAM (scan 6.3 GB).
Missed on the whole genome: 2,478 are e1-1 loci with one and the same score, 67.9 bits, just above the cut 67.8 (cause in fastsear
not traced). 968 lie 5 bits or more above the cut; the scan has a run at every locus without any overlap in fastsear's output (3,125
of 3,125), so the scan sees them and the later alignment step differs. The four traced lie where two copies stand side by side: sear joins
them into one locus, in two cases only because its window ends inside the second copy; fastsear keeps them apart, and each alone
can fail the 0.8 length rule. Which answer is better was not decided. fastsear also does not write sear's .bnk and rawhits files.

## Two side-by-side copies reported as one locus (measured 2026-12-15, unfinished: alignments still to be made)

Rule: two SINE copies take two lines in the `sear` result. They take one line only when their hits for the same query overlap or touch;
this section counts that exception. The same pair can take one line for one query and two for another (NC_080169.1:121,564,878-121,565,399:
one line with e2-3longA, two with e2-1 and with e2-4). SINEderella then merges the hits of all queries (`merged_hits.bed`): there this one checked pair is one line.

Question (owner, "yes"): how often does `sear` join two neighbouring copies into one locus? `sear` e450a22, default settings,
hedgehog chromosome NC_080169.1 (127.35 Mb), 8 queries. Work folder `therioserver:/home/toki/tmp/sbs/` (scripts `run.sh`,
`pairs2.sh`, `fl.sh`; result table `chr/all2.tsv`). Nothing in `sear` was changed.

Method: every locus at least 30 bp longer than its query is realigned to the query with one query length added on each side.
A locus counts as joined when two alignments on the same strand cover separate genome stretches, share at least half of the
query, and each overlaps the locus by at least 30 bp.

- Control, planted genome: all 27 loci that hold two planted copies were flagged; no locus with one copy was (including
  copies with 30- and 100-bp insertions). Pairs planted 20 and 200 bp apart were never joined.
- Chromosome: 448 of 221,807 loci (0.20 %, summed over the 8 queries; one place can be found by several queries; 409 distinct
  places). In 149 (0.07 %) both copies pass the length, identity and score limits alone, so one copy is lost from the count. In 285
  only one passes, in 14 neither does: there the number of copies is not reduced, but the locus boundaries are too wide.
- Most affected: e2-3longB 67 of 11,553 (0.58 %), e2-3longA 173 of 34,492 (0.50 %), e2-4long 70 of 17,999 (0.39 %); least: e2-4 32 of
  53,858 (0.06 %).
- Cause: in 422 of 448 the two alignments touch exactly, and `bedtools merge` joins touching intervals. In the other 26 there is a
  gap of up to 104 bp. In the 8 of these looked at, either a third, shorter alignment fills the gap, or one of the two overlapping
  windows ends an alignment at a different point.
- Neighbours 0-10 bp apart on the same strand that stay two loci: 1,106, so joining is the rarer outcome.

Alignments (2026-12-15): of the 416 joined loci that could be tested, 20 have both outer 150-bp flanks without any other match in the
genome. The e2-3longA cases (7 joined pairs, 5 joined with one partial copy, 12 pairs kept apart) are in
https://github.com/Toki-bio/Tal/blob/main/eri/alignments/eeu_NC080169_e2-3longA_side_by_side.aln.fa . In all 7 joined pairs the second copy
starts directly after the A-rich tail of the first, with no other sequence between, and the cut point varies: separate insertions.
`sear` was left unchanged (2026-12-15): the effect is 0.2 % of loci. In the one pair checked in run bank11c, SINEderella also joined the two
copies when it merged all queries; how often that happens was not measured.
