# Internal pre-submission review V10.6

Four simulated reviewer perspectives, not independent external peer review.

## A — Statistical design (major revision)
- The 200 grids are selected using 2022 observed casualty counts. The exclusion-2022 analysis is temporal replication within this selected domain, not independent validation. Consider a sensitivity excluding the selection year from grid selection or extending to all supported grids; report limitations if infeasible.
- Continuous temperature and wind coefficients are conditional on their respective extreme indicators; avoid interpreting them as unconditional slopes across percentile thresholds.
- Holm controls nine tests within each model, not the entire exploratory development process. Retain post-analysis freeze language.
- Conditional severity OR and collision IRRs cannot establish outcome-specific effect modification without a common estimand and formal comparison.
- Spatial HAC on grid-aggregated scores is a sensitivity analysis, not an assurance of independent residuals. External replication fails Holm at 100/200 km. No evidence of rainfall-year interaction is not equivalence.

## B — Data and exposure (major revision)
- Add a map of selected grid cells and coverage, and cohort flow diagram. Report observed exclusions and spatial selection explicitly.
- Verify official 2025 STATS19 release/version and severity reporting definitions. Report recorded versus adjusted severity with model-derived adjustment caveat.
- Use total precipitation consistently; 0–1 h denotes the last complete hour before the assigned timestamp, not a continuously moving hour before the collision.
- Same-source agreement does not independently validate ERA5 or all control-hour exposures. Do not imply that 2024 wind heterogeneity is explained by data alignment.
- Quantify the extent of casualty-level exclusions (4,581 / 85,336) and assess selection implications.

## C — Scientific positioning (major revision)
- Prior pedestrian-specific temporal instability research exists: see Temporal stability of pedestrian injury severity in pedestrian-vehicle crashes (https://www.sciencedirect.com/science/article/pii/S2213665721000282) and Analysis of pedestrian accident severity by considering temporal instability and heterogeneity (https://pmc.ncbi.nlm.nih.gov/articles/PMC11168312/). Novelty is the combined hourly meteorology, matched frequency outcomes and temporal/spatial robustness, not temporal instability per se.
- Emphasize all-collision immediate precipitation as the supported principal finding; severity and KSI estimates are exploratory and specification-sensitive.
- No walking exposure denominator or causal intervention evaluation. Avoid implying climate-change attribution.
- Distinguish calendar winter 2024 from a contiguous meteorological winter; no formal seasonal interaction test.

## D — Reproducibility and presentation (major revision)
- The 12 figure files were generated successfully, but visual inspection remains outstanding.
- Supplementary Information is a linked index, not a self-contained supplement. Create a portable archive and complete environment manifest.
- Complete author-confirmed declarations, data/code availability and AI-use disclosure as applicable.
- Publisher author guide at https://www.sciencedirect.com/journal/accident-analysis-and-prevention/publish/guide-for-authors was inaccessible during this check. Do not certify journal-specific compliance.
- This round rechecked reference identifiers 1,2,3,4,11,16–24 (14 entries); remaining 11 require fresh verification, and full author/volume/page metadata is not yet complete. Do not add citations solely to achieve an arbitrary count.

## Decision
Major revision before submission. No primary model changes justified solely by these internal reviews. Priority: document coverage, correct interpretation of slopes and exposure timing, strengthen novelty positioning, complete references and archive.
