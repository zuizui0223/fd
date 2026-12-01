# FD — visitor morphology and interaction networks

*External-source functional diversity and pollinator channels.*

**Source-first boundary (28 November 2026):** this repository owns only verified external biological inputs, independently of analysis technique. Project GBIF island incidence, integrated floral/reproductive trait ledger, derived aggregates or cohorts selected from those data belong to [island](https://github.com/zuizui0223/island), even when mixed with external source pools or animal observations. This supersedes the theme-first assignment in PR #76. Prior shared-source results and code are preserved for provenance only, not active FD research or independent evidence. See [island's source-first contract](https://github.com/zuizui0223/island/blob/docs/source-first-ownership-20261128/docs/source_first_research_ownership_20261128.md).

## Scientific focus and dissertation roles (1 December 2026)

The current FD manuscript focuses on **visitor morphology and plant–visitor interaction structure**, not insular floral assemblage change. The complementary island project focuses on **plant-side floral and reproductive composition on islands**. These scientific emphases clarify the existing source-first policy; they do not replace it, authorize a transfer, or imply that all external data are animal data. External-only floral measurements may remain in FD; every own-flora-dependent animal-channel analysis remains in island. The frozen GloPL H3 supporting-evidence exception and existing island S12 evidence are unchanged.

| Research component | Main question |
|---|---|
| island (Chapter 1) | How do island plant assemblages differ in reproductive systems and floral-trait combinations along geographic gradients? |
| FD (one general manuscript) | Do plant-associated visitor morphologies remain similar across spatial visitor-species turnover, and how are they associated with particular partners? |
| izu-core (Chapter 2, theoretical bridge) | Under what conditions might changes in available visitor channels alter plant responses? |
| Izu fieldwork (Chapter 3, proposed integration) | Can replicated same-plant observations across islands connect floral traits, actual visitors and reproductive outcomes? |

The single FD submission candidate is *Morphological continuity and constraints in the spatial reassembly of plant–visitor interactions*, prepared for Functional Ecology author review: [PR #93](https://github.com/zuizui0223/fd/pull/93). Sources are EuPPollNet, EuPollTrait, the Zurich garden dataset and the published hummingbird networks. The Bombus composition and nearest-size results concern recorded visitors, not measured pollinator loss or functional substitution. The Caribbean finite-web calculation is a structural/statistical illustration, not an island effect. The registered [inter-island feasibility audit](docs/FD_ISLAND_EXTENSION_DECISION_20261201.md) failed: no within-study-year exact same-plant island-pair comparison in validation, and only one contributing source group in discovery. Do not estimate an island effect from these samples.

The dissertation synthesis, rather than either standalone manuscript, can connect plant-side patterns and visitor-side associations through a channel-dependent hypothesis and prospective Izu tests. FD does not require an island manuscript citation to be submitted. The number of island papers remains an author decision; the selected Chapter 1 PRSB baseline is unchanged. See [role and inference boundary](docs/FD_ISLAND_DISSERTATION_ROLES_20261201.md) and [proposed island README text](docs/ISLAND_README_SCOPE_PROPOSAL_20261201.md).

## Other external research and source archive

- Publisher GIFT native lists with external NHM, Wang and AusTraits floral measurements; [coverage and effect audit](docs/EXTERNAL_FLORAL_REPLICATION_INTAKE_20261126.md). Raw length direction is promising but holdout geographic and conditional genus gates failed.
- Independently sourced bird, bee, butterfly and bat occurrence/range/checklist, diet and functional trait studies.
- Independent EMLN visitation networks, external nectar and reward datasets, and GloBI only without own-DB cohort dependence.
- No project botanical inputs, including public aggregates, in new active FD workflows. Shared geography and generic code are neutral if not fitted to own biological observations. Source-file independence is not proof of independent original observations.

## Archive and boundary checks

[Shared-source archive](shared_db_research/README.md) is read-only historical provenance; no deletion or new raw transfer. Own-dependent analyses should continue in island. [External source index](docs/EXTERNAL_SOURCE_RESEARCH_INDEX.md).

```sh
python scripts/check_external_source_boundary.py
python -m pip install -e '.[test]'
python -m pytest -q
```

Static file allowlist and own-source marker screens do not prove all transitive source ancestry. Audit source chains and cohort selection before activating new workflows. Preserve all nulls and avoid duplicate publication or claiming measured pollinator replacement from morphology.
