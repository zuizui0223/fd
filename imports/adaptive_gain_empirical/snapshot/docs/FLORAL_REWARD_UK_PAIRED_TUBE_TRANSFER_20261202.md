# UK measured nectar/pollen and fixed tube-cue transfer — 2026-12-02

Exploratory measured-source validation, not yet an independent replication. No publication/source overlap audit against the original Keasar–Bodner compilation has been completed (Europe PMC supplementary archive HTTP 503). UK source acquisition itself succeeded. No claim of observed decision policy, sensory cost, or cognitive mechanism.

## Provenance

- Nectar: Baude et al., EIDC DOI 10.5285/69402002-1676-4de9-a04e-d17e827db93c.
- Pollen: Baude et al., EIDC DOI 10.5285/0b454d53-dfe7-48fd-9e18-b683d004b159.
- UK source archive: Actions artifact 15595768637, SHA256 814b444b12cf81fa82e2814bd976c96922dfd93709c280fd7d12d9107e01ae72 (run 46866611940). The job failed only at acquisition of the old supplement; both new source ZIPs passed ZIP integrity checks. Pollen data member hash agrees with the earlier Stage124 acquisition.
- Stage125 morphology artifact SHA256 7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32, frozen outcome-blind author morphology tube bins.
- Script: research/floral_reward_uk/paired_uk.py. Executed locally with sklearn 1.8.0, pandas 2.2.3, numpy 2.3.5. Local script SHA256 ba213078beb13db7f5a1684c7c2ff2e115fb3378082d77d35d97762fe587d8ec; result JSON SHA256 e1d60b4eb213bb008bc2ae54387a293cea4236c60309d36eebe22a0f5b926aae.
- Supporting documentation explicitly defines species-mean nectar as measured sugar in 24h bagged flowers, not annual modelled productivity. Direct reaggregation of the raw bagged flower records reproduces all 173 matched species means within rounding (0.00501 µg), and all 173 sample counts exactly. Pollen grain number and volume are distinct production quantities; volume is calculated from measured components, with corrected volume additionally using dicliny factors.

## Admission

3303 nectar flower records, 175 recorded species, 2899 bagged records. Exact literal binomial join to unchanged accepted pollen name: 146 rows, of which 140 have a measured nonnegative nectar mean and positive sample count. Morphology join: 77 rows; all 77 pass family agreement. Primary positive-only, historical pollen collection cohort: 70 species, 59 genera, 24 families. Pollen volume cohort: 68 species, 57 genera, 24 families. Historical collection includes 2011, 2012 and 2011/2012; this does not establish same location or same sampled individual.

## Fixed test

Five grouped folds, genus or family held out, identical folds across two targets. Log10 outcomes for positive-only analysis; separate zero-inclusive log1p nectar sensitivity. Fixed ridge alpha=1 on standardized ordinal tube bin; training-only intercept and variance scaling. Goal known before cue selection; policy acquires tube for nectar, none for pollen. Comparator randomly assigns tube acquisition with probability 1/2 independently of goal. Equal target probabilities; mean cue count matched, not pathwise count. Gain = ((L0N-L1N)-(L0P-L1P))/4 in train-variance-normalized loss units. Costs cancel. Unlike the Stage130 relative-skill summary, this is a direct standardized loss contrast. 2000 fixed-OOF group bootstrap draws, descriptive conditional on fitted models, not a refitted inferential CI.

| Historical positive cohort | Held-out group | n | Nectar relative skill | Pollen relative skill | Gain | Positive folds | Descriptive 95% group bootstrap |
|---|---|---:|---:|---:|---:|---:|---|
| grain number (primary) | genus |70|0.077|0.001|0.0205|4/5|[-0.0806,0.1020]|
| grain number (primary) | family |70|0.033|0.034|-0.0011|4/5|[-0.1130,0.1084]|
| total volume | genus |68|0.130|-0.039|0.0493|4/5|[-0.0494,0.1328]|
| total volume | family |68|0.051|-0.051|0.0286|4/5|[-0.0856,0.1441]|
| corrected total volume | genus |68|0.130|-0.032|0.0476|4/5|[-0.0509,0.1324]|
| corrected total volume | family |68|0.051|-0.042|0.0258|4/5|[-0.0888,0.1392]|

All descriptive intervals include zero. Primary grain count outcome does not reproduce positive gain under family holdout. Volume outcomes show directionally positive estimates but do not establish robust replication. Historical zero-inclusive grain sensitivity yields +0.0619 (genus) and +0.0475 (family); this changes both cohort and nectar transformation and cannot isolate the effect of zero inclusion. Retain the primary null/negative and do not choose volume or zeros post hoc as the primary outcome.

## Next gate

Recover exact old reward source archive and establish species and measurement/publication overlap (including earlier pollen subsets reused in later compilation); then rerun disjoint support. Continuous tube length, if recoverable, is a distinct sensitivity versus the frozen ordinal bin. No geographic independent replication or observed animal allocation. Draft only; do not merge into main.
