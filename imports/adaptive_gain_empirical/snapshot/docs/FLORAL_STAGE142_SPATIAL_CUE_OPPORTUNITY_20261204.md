# Stage142 — exploratory geographic opportunity and residual correspondence (2026-12-04)

## Stage141 completed: stop claiming lineage-independent congeneric filtering
Run 47002380462 success; actual downloaded result artifact 15670966303 ZIP SHA256 dac2985602f8ab20112b000cb2b93aee4aa81f0fe812e7efecddc9aceb215b8c independently verified. Native/candidate exact prior source replay. Conditional congeneric discordance, all direct candidate pools:
- Hue 193 regions .135964931 observed vs genus-range .142322199, residual -.006357268; coherent genus-range shuffle centered tail .666.
- Tube 228 regions .407212885 vs .420749514, residual -.013536629; tail .724.
- Shape 220 regions .053933517 vs .051863043, residual +.002070474; tail .218.
- Symmetry 221 regions .016961411 vs .018739438; residual -.001778028, insufficient movable support.
- Same species hue/tube intersection 98 regions: residual +.016249274/-.016282443, paired difference +.032531717, centered tail .207, 95% null [-.043501664,.046906350]. Zero paired joint eligible regions after excluding EuPP/iNaturalist. All prior cohort and source caveats retained. Do not interpret matching residuals as evidence of absence of real selection.

## Actual local Stage142 numerical analysis
Executed code against six SHA256-verified downloaded artifacts in the local container on 2026-12-04. Original Stage140 native regional metrics and Stage141 candidate genus×range residuals, archived WorldClim and GBIF Bombus regional summaries, prior fixed split IDs only (72 exploration,37 holdout), original 72 ERA5 point exposure fields only. Source identity and member names in code. Prior 37 IDs excluded from all models, no previous held-out outcomes used; all other regions used for a new exploratory broad geographic association, not an extension of the original confirmatory split. This is a new endpoint on overlapping species and geography, not independent replication. 367 original WorldClim regions, 350 full climate coverage, 331 with unrepaired geometry, 294 after 37 excluded IDs. GBIF-positive gate observed primary richness >0 and >=5 occupied one-degree cells; missing/zero not interpreted as true absence. WCVP native status is not coflowering or true abundance. Bee recording proxies cells and occurrences are not calibrated survey effort. Mean wind normal is not gust, exposure at flowers or odor transport. ERA5 point alternative uses prior 72 contact-free exploration frame.

Endpoints native S = P(different documented class | same genus) and actual candidate S minus genus-range expected S (Stage141), including structural zeros where no local movable species but congeneric pair support exists. Controls: absolute latitude, sine/cosine longitude, temp/precip/solar/vapour, native documented trait species count, native congeneric pair mass, prior NHM native source richness. Residual adds candidate species count and local movable count. Bee models additionally control recorded cells and occurrences and include wind jointly. All response and continuous predictors standardized midranks on model's fixed complete cohort; coefficients are conditional rank association not causal paths. ERA5 gust15 point models use point latitude/longitude/temp and prior WorldClim precipitation, exclude solar/vapour; no other gust thresholds searched. Gate >=max(60,4*parameters) regions and >=12 spatial blocks at both resolutions. 999 paired geographic block resamples at 20x45 and 30x60 degrees, same fixed design transform, no IID region p-values, leave-one-block diagnostics. Bootstrap does not remove species recurrence or all geographic dependence. No data-driven coefficient selection or heldout tuning. Different trait carriers/category resolutions.

Native endpoints, actual local coefficient and 30x60 block interval:
| Trait | Wind n | Wind beta | 95% | Bee-positive n | Bombus beta | 95% |
|---|---:|---:|---|---:|---:|---|
| hue |261|-.0646|[-.2505,.1911]|120|.1287|[-.3682,.7587]|
| tube|256|-.0904|[-.2431,.1423]|120|.1283|[-.2637,.5193]|
| shape|228|.1023|[-.0611,.2178]|120|.1320|[-.1891,.5657]|
| symmetry|229|.1068|[-.0510,.2278]|120|-.1658|[-.5913,.2123]|

Range/genus conditional residual endpoint:
| Trait | Wind n | Wind beta | 95% | Bee-positive n | Bombus beta | 95% |
|---|---:|---:|---|---:|---:|---|
| hue |160|.072951619|[-.236618,.252343]|111|-.314466906|[-.768194,.193355]|
| tube|190|-.033826934|[-.283162,.182540]|119|-.526452038|[-.926811,.146577]|
| shape|184|.084191258|[-.134720,.220443]|117|-.171763555|[-.518262,.467867]|
| symmetry|185|-.085928512|[-.260141,.066668]|118|.096549819|[-.610193,1.209378]|

ERA5 native hue 72 regions beta -.0380 coarse [-.2768,.2104], tube 70 beta -.1593 [-.6883,.1751]. Other six ERA5 panels fail frozen support (49–58 regions). 18 estimated models, 26 term estimates: all **26** intervals cross zero at BOTH scales. Valid bootstrap draws min 999 fine and 996 coarse, max design condition number 28.727. Local output SHA256 0583383a73c69493c87eb236a728727a15b6b95f6a0aa7f924bb8bf085970457 (library-specific byte formatting; remote numerical anchors rather than forcing same JSON bytes). No material evidence of the simple regional climate/recorded-bee correspondence. Non-null ecological effects still possible, including flower-scale wind and sensory/availability variation unmeasured here. Stop repeating geographic regressions on these same endpoints as a search for positives. Distinguish documented regional opportunity, record-conditioned candidate support, and actual information use. Reproduction workflow newly registered; original source results already computed locally, remote replay not claimed before completion. No main/FD manuscript edits.
