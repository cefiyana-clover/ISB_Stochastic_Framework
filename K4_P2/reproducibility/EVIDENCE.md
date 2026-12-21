# Evidence and reproducibility notes

**Scope** — The manuscript describes the completed Track B K4 P2 experiment under the restrictions in the A3 review. It distinguishes published assays, quantities computed from those summaries, synthetic outcomes, conditional numerical support and untested transfer claims. The preserved decision states in the original data refer to their respective stages of review.

## Source chain

| Item | SHA-256 |
|---|---|
| Original DOCX containing the earlier LaTeX | `fd5f3ac40f30d163376c41bb60923cb4dc39af69a083687259ef3ffbe808de2d` |
| K4 P2 input archive | `378888f683a0606e011596eca44e7e5eb8ffb0267609ddbae02e4f202103dd52` |
| P2 runtime manifest with 554 file entries | `b092d4b77c58cad6a1e8a96e87ad3db5e2d02b284efc412e2436f90d33a54f57` |
| Original P2 result ZIP inside the 50k evidence package | `1859475dc8376b6d543d9e185db0b4f77101a8948311cc081e970caf2161189b` |
| Device diagnostic JSON | `df9782185c635415bb836fa23c08a9c269edd25071cb139ed4acdf3768041ffb` |
| A3 evidence archive | `06fdd767606134d70c54d8f34047e1bc3628fc7d9204b4048879bcc42799e516` |

The source archives are retained separately. The files in `data/` are selected exports. An alias in `source_hashes.csv` identifies the parent inside the source chain. The aliases `run`, `a1`, `a2` and `a` refer to production, the first audit, the extended audit and A3, respectively. The aliases `v`, `b` and `cp` identify the scientific vault, its Track B design and its CP96 reference. One derived file, `design_50000.npz`, combines the first 50,000 axis rows with profile identifiers, cell indices, block indices and axis names. It was checked against both regimes' bound tasks and the saved profile order. No outcomes were resimulated.

## Figure and table crosswalk

| Item | Input within data/ | Construction or interpretation |
|---|---|---|
| Fig. 1 | roots.csv, results.json | Six starting roots and the turn. Sum the confirmed counts in challenges.fixed_root_controls. Each of 24 cells contains 64 paths. The grid audit uses independent cases. |
| Fig. 2 | roi.csv, W.npy, results.json | Project x and y only. Rank weights for display, retain all entries in the model. Recover the matched full contrast by adding the full-minus-disconnected difference to the disconnected value. |
| Fig. 3 | paired_50000.npz | Count observed confirmations at or before each time fraction and divide by 50,000. Retain the status flag when the restricted time is one. |
| Fig. 4 | design_50000.npz, paired_50000.npz | Cell index equals five times the capacity band plus the challenge band. Each count has denominator 2,500. |
| Fig. 5 | results.json | Average marker.threshold_cadence over the eight evaluation blocks. Select cadence index 1. Rows select the threshold at 16 and columns the threshold at 90. The 0.50 pair was prespecified. |
| Fig. 6 | paired_50000.npz | Plot signed differences through the two raw Q coordinates. The coincident zero pairs are counted once in the annotation. |
| Fig. 7 | results.json | Read challenges.switch for PostPair, PostG, PostU and PostR3. Recovery times are restricted at 450. No event times are interpolated from the 21-point reporting grid. |
| Table 1 | S6.csv, S6_contrast.csv and cited primary studies | Recalculate the ratio of group means. The two separate case comparisons in S6 remain outside the principal cohort contrast. The assay summary is transcribed from the reference package. Original experimental records were unavailable. |
| Table 2 | track_b_pcq.csv, audit_PCQ.csv, audit_PCQ_blocks.csv, independent_PCQ.json | Rebuild the five components from eight held-out blocks, including both within-block extrema of P09. See production_pcq.csv for the original status and reason fields. |

## Numerical checks

- The paired array has one row per synthetic profile. Arrays ending in `_confirm_16_90_ticks` and `_recovery_16_90_ticks` use columns 16 and 90 in that order. Nonnegative values are integer ticks of 0.1 model time. A value of −1 denotes no observed confirmation or recovery. The primary time origin contains no prior episodes. In the separate switch experiment both sites were already confirmed. The script verifies earliest times, tied sets and observed recoveries against the saved summaries.
- The analysis reads the first primary path in each regime per profile. The design file contains 16 digital blocks numbered 0 to 15 and an IID component coded −1. The profile-level contrasts use paired differences. The supplementary intervals in audit_master.csv are descriptive. Replicas from other panels do not increase these denominators.
- The numerical scripts retain both stable and adverse results. T09_controls.json covers deterministic checks. T13_T21_T22.csv and T22_intervals.csv cover the core and alternative grid checks. audit_T12.csv summarizes the paired regression checks. T14_inputs.npz contains the smaller verification fit. Its 256/256 split cannot substitute for the 20,480 held-out IDs. The script fits that small regression independently and verifies its three losses. It checks the full-panel summaries from stored block losses without refitting every original trajectory.
- In T15, S and L denote the split and log-coordinate methods. The suffix k means 1/(640k). The primary reference remains L4. T15_build.json describes the additional L8 selector. FOLD_ID_map.csv links the 384 verification cases across orderings. audit_FOLD_348.csv contains tail and RMS statistics. audit_FOLD_87.csv contains nested trends and audit_FOLD_17.csv gives the spatial decomposition of the increases at the finest primary comparison. T15_ROI90_sensitivity.csv and T15_ROI90_changes.csv preserve off-primary timing differences.
- T18 logical state equality is weaker than replaying a byte-identical build and frame. The raw diagnostic records the original broad error message. audit_summary.json and audit_T01_T23.csv describe the later distinction. A favorable interval does not override a missing control or release condition.
- The empirical observations are independent literature findings. The simulation does not contain newly measured ATP, human exposure histories or clinical outcomes. The score-only lower bound in the discussion is a post hoc deterministic consequence of the discordant pairs. It is neither a fitted classifier nor an estimate of external prediction error.

## What can be reproduced

A CPU can reproduce the seven figures, paired summaries, several control calculations and checks against the exported evidence. The three original P2 illustrations are supplied as unmodified reference copies. The archive excludes the full runtime, provider storage, binary compilation environment, complete state histories and full per-replica training data. The checks cannot verify every low-level operation or extend the scientific acceptance domain. The program exits with a nonzero code if an input hash or checked equality fails.
