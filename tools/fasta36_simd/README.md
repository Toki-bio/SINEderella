# Patched ssearch36 for sear

`sear` uses, in this order: `SEAR_SSEARCH` if set; `tools/fasta36_simd/bin/ssearch36` if it has been built; otherwise
`ssearch36` on PATH. It prints the one it uses (`ssearch36: ...`).

Build once per machine (x86-64, needs git, patch, make, gcc):

    bash tools/fasta36_simd/build.sh

## What the patch changes

In sear's search about 90 % of ssearch36's CPU time is one scalar loop in `sw_walign()` (`src/wm_align.c`): for every
reported window it fills a query x window table one cell at a time only to find where the best alignment ends, and again
on the leftover pieces when it looks for further alignments (profile with `perf`, 2026-12-15). `sw_fwd_simd.diff` adds an
exact SSE2 version of that pass (16-bit lanes; it falls back to the original loop when a score could overflow, i.e. queries
longer than about 6,000 bp). It returns the same score and the same end cell; a check build compared both on every call
(at least 131,000 calls) with no difference.

Measured (therioserver, 16 threads; details and sources in `docs/WINDOW_SIZE.md`, "Faster ssearch36"):

| sear run, 8 hedgehog SINE queries | conda ssearch36 36.3.8g | patched | output |
|---|---|---|---|
| chromosome NC_080169.1 (127 Mb) | 344.3 s | 155.6 s | 24 of 24 files identical |
| contig NW_026647136.1 (2.3 Mb) | 27.1 s | 18.7 s | 24 of 24 identical |
| 400 *Galemys pyrenaicus* scaffolds (51 Mb) | 137.4 s | 90.1 s | 24 of 24 identical |

`build.sh` builds the patched and an unpatched ssearch36 from the same source and installs the patched one only if both
give identical rows on a planted-copy toy.

The patch is against FASTA36 tag `fasta-v36.3.8g` (github.com/wrpearson/fasta36, W. R. Pearson; Apache License 2.0), the
version bioconda installs. The source needs `-std=gnu17` with gcc 14 or newer. Agent report with the profile:
Toki-bio/knowlege `methods/exact-repeat-masking/sine_prefilter/agent_report_sear_realign_cost.md`.
