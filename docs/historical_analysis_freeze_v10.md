# Historical analysis freeze candidate — V10.0

## Status and scope
The historical analysis is ready for manuscript drafting, subject to source citation review and final reproducibility checks. This is a post-analysis specification freeze, not preregistration. No further exploratory analysis is required to establish the principal rainfall finding. Future climate projections are a separate work package.

## Principal specifications
- 2021–2025, 200 ERA5 grids selected using 2022 casualty counts; fixed 1991–2020 local climatology.
- Conditional Poisson for all pedestrian collisions (82,037) and collisions involving at least one pedestrian KSI (25,529). Strata: grid, local calendar year/month, weekday, hour. Grid-cluster covariance.
- Recorded casualty KSI logistic regression (80,755 complete cases; 25,355 KSI), police force-by-year fixed effects and individual, road and temporal controls. Grid-cluster covariance.
- Nine weather terms: absolute temperature per 5 degrees C, local hot/cold indicators, wind per 5 m/s, extreme wind, and four mutually adjusted nonoverlapping binary rainfall windows (0–1, 1–3, 3–6, 6–24 hours; >=0.1 mm).
- Holm correction across the nine weather terms within each model. Ordinary pointwise 95% confidence intervals, not simultaneous intervals.
- Primary results table: results/c5_three_outcomes_main_verified.csv. Full estimates and sensitivity outputs retained separately.

## Candidate manuscript results
Immediate rainfall was associated with higher all-collision frequency (IRR 1.074, 95% CI 1.038–1.111; Holm p=0.000514). The association persisted when 2022 was excluded (IRR 1.065, 1.023–1.110; Holm p=0.02377) and in 2024–2025 (IRR 1.080, 1.037–1.124; Holm p=0.00189). Full five-year spatial HAC sensitivity retained statistical support at all tested bandwidths; external temporal replication did not pass Holm at 100 or 200 km. Immediate rainfall associations with KSI collision frequency (IRR 1.059) and conditional recorded KSI severity (OR 0.938) did not pass primary-model Holm correction.

Temperature and wind associations varied across years. Continuous wind heterogeneity Holm p=2.403e-6 for all collisions and 0.001099 for KSI collisions. Five-year pooled wind associations did not pass correction. Exploratory 2024 diagnostics found winter (January, February and December of calendar year 2024) wind IRRs of 1.281 and 1.380 for all and KSI collisions, respectively, with within-outcome four-season Holm p=1.795e-8 and 0.001995. Seasonal heterogeneity was not formally tested. Excluding ten influential grids retained the all-collision association (IRR 1.116, Holm p=9.239e-7); KSI association remained positive but did not pass correction (IRR 1.103, Holm p=0.1011). Influence-based deletions are diagnostic only, not primary sample selection.

## Interpretation
The strongest evidence concerns short-term rainfall and recorded collision frequency, not per-walking-trip risk. Do not infer causal mechanisms, protection, climate adaptation, or a formal difference between the three outcome associations from their estimates or significance. Outcome units and conditioning differ. Same-source weather pipeline agreement does not validate ERA5 against independent observations. Fixed grid selection is not nationally representative. Temporal replication shares the same grid domain and is retrospective.

## Source runs
- O5 occurrence: 47141517086
- Severity disjoint rainfall: 47156568119
- Five-year heterogeneity and spatial HAC: 47176897515
- Exposure alignment: 47179763343
- Wind diagnostics: 47193689057

## Remaining manuscript gates
1. Verify bibliography and official STATS19/ERA5 documentation; reconcile reporting changes.
2. Generate publication figures directly from verified CSVs, with pointwise interval labels.
3. Archive frozen inputs and environment manifests beyond temporary Actions artifact retention, subject to redistribution rules.
4. Draft Methods, Results, Discussion; retain full null and sensitivity findings.
