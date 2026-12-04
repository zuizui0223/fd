# Integrated figure package (2026-12-04)

All observed values are extracted from pinned successful-job receipts in `figure_data.json` (including source run, job, blob and URL). `figure_source.csv` is the long-form plotting table. Rebuild using `node scripts/render_integrated_geographic_complementarity.mjs`; `--check` verifies byte-for-byte against the committed SVGs. No raw occurrence or taxon-location rows are exported. The SVG renderer was executed in the authoring environment; remote CI independently checks the saved files. Figures are draft vector figures, not journal-specific final layouts.

**Figure 1.** Synthetic example of fixed two-candidate allocation. The target is not recorded in any donor. Each candidate is recorded in two of four donors. The distinct congeneric pair covers two donors; the mixed pair covers four. Equal individual record rates alone do not determine joint coverage. This is not an empirical result.

**Figure 2.** (A) Single-candidate documented presence, same versus other genus; native plant and host-candidate cohorts differ. (B) Two-candidate coverage on the distinct fixed-portfolio support. (C) Exact pair-product and covariance contributions to mixed-minus-same coverage. Bars are descriptive means. Numbers of positive focal units refer to the covariance contrast. No inference that effect sizes differ between the two source frames.

**Figure 3.** (A) Retrospective common-anchor diagnostic with identical realized second-candidate nonrecording counts. (B) Four-way near/far specificity contrast on matched focal targets. Horizontal ranges are leave-one-focal sensitivity ranges, not confidence intervals. Unsupported plant and host-candidate panels are reported as missing, never as zero. The near-specific positive hypothesis is not supported.

(C) Five-fold region-record masking: training-only candidate matching, fixed unique-focal and fold gates. Bees 4/12 unique focals and 0/5 qualifying folds; plants 17/30 and 5/5. Both support gates failed; no held-out coverage effect is estimated. Repeated focal-fold rows do not increase the unique focal count.
