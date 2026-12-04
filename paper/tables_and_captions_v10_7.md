# Manuscript tables and figure captions — draft V10.2

## Table 1. Study population and analytic flow

| Year | Weather-matched casualties, full domain | C5 casualties before covariate screening | Complete-case severity records | C5 collisions | C5 KSI collisions |
|---|---:|---:|---:|---:|---:|
| 2021 | 16,646 | 14,989 | 14,242 | 14,450 | 4,359 |
| 2022 | 19,322 | 17,705 | 16,752 | 17,011 | 5,276 |
| 2023 | 19,251 | 17,349 | 16,389 | 16,705 | 5,356 |
| 2024 | 19,172 | 17,283 | 16,400 | 16,657 | 5,176 |
| 2025 | 19,976 | 18,010 | 16,972 | 17,214 | 5,362 |
| Total | 94,367 | 85,336 | 80,755 | 82,037 | 25,529 |

C5 denotes the fixed 200-grid domain selected using 2022 casualty counts. Severity records and collision events are distinct units. Sources: frozen cohort audits and occurrence run 47141517086.

## Table 2. Five-year weather associations

| Exposure | All collisions IRR (95% CI); Holm p | KSI collisions IRR (95% CI); Holm p | Conditional casualty KSI OR (95% CI); Holm p |
|---|---|---|---|
| Temperature (+5 °C) | 1.016 (1.002–1.030); 0.228 | 1.036 (1.006–1.067); 0.156 | 1.035 (0.999–1.071); 0.398 |
| Local hot extreme | 1.010 (0.985–1.036); 1.000 | 0.981 (0.931–1.033); 1.000 | 0.953 (0.895–1.015); 0.672 |
| Local cold extreme | 1.024 (0.972–1.080); 1.000 | 1.050 (0.976–1.130); 0.751 | 1.017 (0.929–1.114); 1.000 |
| Wind (+5 m/s) | 0.992 (0.973–1.012); 1.000 | 0.972 (0.939–1.006); 0.538 | 0.989 (0.954–1.025); 1.000 |
| Local wind extreme | 1.025 (0.979–1.072); 1.000 | 1.086 (1.004–1.174); 0.238 | 1.080 (1.000–1.165); 0.398 |
| Precipitation 0–1 h | 1.074 (1.038–1.111); 5.14e-4 | 1.059 (1.009–1.111); 0.156 | 0.938 (0.891–0.988); 0.140 |
| Precipitation 1–3 h | 0.989 (0.962–1.017); 1.000 | 0.988 (0.939–1.039); 1.000 | 1.000 (0.938–1.066); 1.000 |
| Precipitation 3–6 h | 0.977 (0.956–0.998); 0.236 | 0.949 (0.909–0.991); 0.156 | 0.960 (0.918–1.005); 0.475 |
| Precipitation 6–24 h | 0.986 (0.970–1.002); 0.529 | 1.010 (0.979–1.043); 1.000 | 1.023 (0.988–1.059); 0.791 |

The severity model contains 25,355 recorded KSI casualties. Intervals are pointwise 95% CIs. Holm p-values adjust nine weather terms separately within each model. Source: results/c5_three_outcomes_main_verified.csv.

## Figure captions

**Figure 1. Weather associations across three pedestrian safety outcomes.** Five-year conditional Poisson estimates for all and KSI collisions and logistic estimates for recorded casualty KSI. Points and whiskers show ratios and pointwise 95% confidence intervals. Filled points indicate within-model Holm-adjusted p < 0.05. The panels use different outcome units and estimands.

**Figure 2. Temporal replication of immediate precipitation associations.** All-collision IRRs for the first complete hour of precipitation (at least 0.1 mm), controlling for three earlier nonoverlapping precipitation windows and other weather covariates. Year-specific and pooled estimates share the same fixed spatial domain. The exclusion-2022 and later-year samples overlap; they are not independent experiments.

**Figure 3. Spatial covariance sensitivity.** All-collision immediate precipitation IRRs with grid-cluster and spatial HAC covariance at 50, 100 and 200 km. Point estimates are invariant to covariance specification. Filled markers denote within-model Holm significance.

**Figure 4. Annual variation in temperature and wind associations.** Annual conditional Poisson estimates per 5 °C or 5 m/s for all and KSI collisions, with pointwise 95% CIs. Connecting lines are descriptive and do not imply trends. Formal annual interaction tests are reported separately.

**Figure S1. Fixed ERA5 study domain.** Locations of the 200 selected 0.25-degree cells and recorded pedestrian collision counts aggregated over 2021–2025. Colour encodes log10(count + 1), labelled in original count units. The cells were selected using 2022 casualty counts; they are not a nationally representative sample. Base geography: Natural Earth.

**Figure S2. Study population and analytic flow.** Progression from recorded pedestrian casualties through weather linkage and spatial selection to collision-level and complete-case casualty-level analyses. KSI collision and casualty counts are subsets of their respective outcome populations, not additional records. Complete-case exclusions are sequential; the collision analysis does not apply casualty covariate exclusions.
