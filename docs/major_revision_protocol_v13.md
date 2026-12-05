# Major revision protocol V13.0 — 5 December 2026

Freeze V12 as historical baseline, reopen manuscript for substantive revision. These are proposed analyses after review, not preregistration or completed results.

- T1/T10: retain preceding completed-hour exposure as temporally ordered baseline; add same-hour exposure (partly post-event) and strictly subsequent-hour lead diagnostic. Shift all four windows consistently. Compare on common support and verify recovered preceding-hour values against archived panels. Lead association need not vanish because precipitation is serially correlated. Pilot retrieval 2022 batch 0 deployed, not yet fitted.
- T2: explicit models=era5 verified in climate_batch_probe.py. Audit police weather and surface conditions against ERA5 as imperfect event-only proxies; obtain independent station/radar subset if available. Threshold sensitivity 0.2, 0.5, 1.0 mm. Pending.
- T3: local-time matching confirmed in original code; exclude ambiguous DST hours as before. Evaluate holidays and January–July 2021 exclusion, school calendars where supported. Pending.
- T4/T9: matched-hour descriptive statistics deployed, not population-wide exposure estimates. Any model-associated excess counts require explicit assumptions and uncertainty; no causal attributable burden. Coastal land mask and low-temperature sensitivity pending.
- T5: emphasize exclusion-2022 estimate 1.06549 (1.02261–1.11018), Holm p=.02377 under grid clustering; larger-bandwidth HAC does not retain correction. No independent holdout claim. Year interaction raw p=.39387649, Holm p=.41519091. Specification curve pending harmonized estimands; do not pool incompatible OR/IRR or count duplicate replays.
- T6: verified CSV all:all:dose log_r01 IRR 1.3105873 (1.2192034–1.4088208); log_r36 IRR .9549239 (.9296401–.9808953), nine-term Holm p=.00675391. Report both and contrasts using exp(beta*log(1+mm)).
- T7: grid/date and grid/week inclusion-exclusion score sandwich deployed; probability-centred hour score allocation; report eigenvalues and cluster counts. Conditional strata couple dates and hour allocations are not unique; further sensitivity required. Narrow HAC intervals do not add independent evidence.
- T8: annual interaction family nine terms per outcome, 2022 reference does not change joint Wald hypothesis. Joint KSI versus non-KSI and 2023 influence diagnosis pending.
- T11: verified CSV 2025 temp5 IRR 1.1297717 (1.0941770–1.1665243), Holm p=1.7168263e-11; annual heterogeneity Holm p=3.8075916e-12 for all collisions. Seasonal and influence diagnostics pending.
- T12: proposed title Short-Term Weather and Recorded Pedestrian Collisions in Great Britain: Associations Across Five Years. Speed-limit stratification is not measurement of actual speed. Literature claim checks pending.
- T13: V12 archive replay 147/147 comparisons passed, permanent deposit and redistribution approval remain pending.
- T14/T15: baseline figure redesign deployed; visual approval and full portable package audit pending.
- T16: sole author, University of New Mexico, USA; no funding. Name, email, competing interests, ethics and AI-use disclosure remain for author confirmation.

No new statistical results claimed until workflows complete. Do not overwrite verified V12 outputs.
