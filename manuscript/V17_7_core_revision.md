# Second-round replacement sections — verified core

## Title
Temporal Alignment and Intensity-Dependent Associations of Precipitation with Pedestrian Collisions in Great Britain: A Five-Year Matched Analysis

## Abstract
Associations between hourly precipitation and pedestrian collisions may depend on exposure-window alignment and precipitation intensity. We analysed 82,037 recorded pedestrian collisions across 200 selected grid cells in Great Britain in 2021–2025 using time-stratified conditional Poisson models. We jointly modelled precipitation during the collision-containing hour, historical precipitation, subsequent-hour precipitation and other meteorological covariates, with whole-stratum calendar year-month clustered inference and within-model Holm adjustment. In a sensitivity analysis excluding the spatial domain selection year (2022; 65,026 collisions), containing-hour precipitation of 1–<2 and 2–<5 mm/h was associated with incidence rate ratios (IRRs) of 1.268 (95% CI 1.167–1.379) and 1.365 (1.182–1.576), respectively; both survived multiplicity adjustment. Lower intensity categories did not survive adjustment. Comparisons of preceding and subsequent hourly exposures, and minute-matched interpolated 60-minute exposures, did not establish robust temporal directionality. Police-recorded rain was present in 27.1% of valid weather records for collisions assigned 0.1–<0.5 mm/h, compared with 66.1% at 1–<2 mm/h. Conditional expected-count experiments illustrated how exposure-window displacement and inclusion of weak precipitation can attenuate hypothetical associations. These findings support intensity-dependent associations and highlight exposure-definition sensitivity; hourly weather and unavailable pedestrian activity denominators preclude causal per-trip risk interpretation.

## Methods
### Study domain and estimand
Retain the frozen 200-grid domain selected using 2022 counts. The 82,037 recorded pedestrian collisions include 25,529 KSI collisions. Year-specific counts are 14,450, 17,011, 16,705, 16,657 and 17,214. Match within grid, local year-month, weekday and hour, excluding ambiguous daylight-saving hours according to the verified reconstruction. Model recorded collision counts conditional on the observed stratum total. Excluding 2022 assesses temporal robustness within the same selected spatial domain, not independent spatial validation.

### Exposure windows
Let h be the UTC hour containing the collision. The containing interval is [h,h+1h), the preceding interval [h-1h,h), and the subsequent interval [h+1h,h+2h). Historical disjoint intervals are [h-3h,h-1h), [h-6h,h-3h), and [h-24h,h-6h). These are anchored to h, not exact collision time. The containing interval is not strictly antecedent; subsequent precipitation is a temporal diagnostic rather than a guaranteed valid negative control. Current and subsequent precipitation use identical intensity bins: <0.1 (reference), 0.1–<0.5, 0.5–<1, 1–<2, 2–<5, and >=5 mm/h. Historical wet indicators use 0.1 mm per interval. Other covariates are temperature, hot/cold indicators, wind speed and extreme wind. Intensity analyses and diagnostic extensions were developed during analysis and review, not prospectively preregistered.

### Inference
Use the exact conditional stratum score, aggregated by local calendar year-month (60 clusters, or 48 excluding 2022), for a sandwich covariance with cluster correction G/(G-1) and t(G-1) reference distribution. Grid clustering, grid/date, grid/week and grid/year-month two-way covariance are sensitivity analyses. Date/week score allocation is not equivalent to clustering complete strata. Flag invalid covariance matrices and ill-conditioned information matrices, rather than silently repairing them. Report pointwise confidence intervals and Holm adjustment within each model's coefficient family; direct hourly contrasts are adjusted in separate families. There is no global adjustment across all exploratory models. Month clustering does not eliminate dependence across calendar months.

### Minute sensitivity
Rejoin frozen collision IDs to the original annual STATS19 collision files; all five source hashes matched and hourly collision and KSI counts were reproduced. Split matching strata into minute-position strata, either half-hour or exact minute. In the half-hour analysis, allow all weather coefficients to interact with the second-half indicator. For minute m, f=m/60, approximate preceding 60-minute accumulation as (1-f)P_prior+fP_same and subsequent accumulation as (1-f)P_same+fP_future. Apply the same minute to every comparison hour. Fit log(1+precipitation) and binary models jointly for the two approximated windows. These approximations assume uniform rainfall within each hour; they are not observed sub-hourly rainfall and can incorporate information from after the collision. Historical covariates remain hour anchored. Repeat excluding collision minutes 00 and 30 and recondition on remaining strata.

### Police weather and surface proxy
Among collision records, compare police rain codes 2 and 5 with fine codes 1 and 4; exclude all other or unknown codes. Compare wet/damp road surface code 2 with dry code 1. Report conditional proportions by ERA5 category and descriptive agreement at thresholds 0.1, 0.2, 0.5 and 1.0 mm. These are collision-only proxies, not a meteorological gold standard, and do not identify error rates in comparison hours.

### Expected-count experiments
Condition on frozen matched stratum totals. Generate synthetic expected counts proportional to exp(log(RR)*I(P_same>=0.5)+log(RR_trace)*I(0.1<=P_same<0.5)). Examine RR=1.1, 1.3, 1.5 and RR_trace=1, 1.05, 1.1. Fit single-predictor conditional models using aligned and displaced binary exposures with thresholds 0.1 and 0.5 mm. In separate experiments apply hypothetical nondifferential false-positive and false-negative probabilities to the >=0.5 mm exposure, repeating each specified error pair 20 times. Outcomes are expected counts rather than sampled stochastic outcomes; Monte Carlo ranges describe classification perturbation, not sampling confidence intervals. No error probabilities are calibrated from police proxies.

## Results
### Intensity-specific associations
The primary reported specification jointly includes current and subsequent intensity categories and historical and meteorological controls. The following estimates use whole-stratum month covariance.

| Current intensity (mm/h) | Full IRR (95% CI) | Holm p | Exclude 2022 IRR (95% CI) | Holm p |
|---|---|---:|---|---:|
| <0.1 | 1 (reference) | — | 1 (reference) | — |
| 0.1–<0.5 | 1.020 (0.985–1.057) | 1.000 | 1.041 (1.000–1.083) | 0.792 |
| 0.5–<1 | 1.095 (1.023–1.171) | 0.165 | 1.098 (1.015–1.188) | 0.343 |
| 1–<2 | 1.244 (1.155–1.341) | 0.000005 | 1.268 (1.167–1.379) | 0.000013 |
| 2–<5 | 1.329 (1.158–1.526) | 0.002030 | 1.365 (1.182–1.576) | 0.001268 |
| >=5 | 1.071 (0.539–2.126) | 1.000 | 1.311 (0.640–2.684) | 1.000 |

Only 18 collisions and 51 matched hours were available in the highest intensity class in the full sample. These data do not establish a downturn at high intensities. In the binary future-adjusted specification, containing-hour IRRs were 1.042 (1.006–1.080; Holm p=0.257) overall and 1.063 (1.021–1.107; Holm p=0.043) excluding 2022. These binary estimates are not the primary intensity estimand.

### Timing diagnostics
Preceding-to-subsequent binary IRR ratios were 1.002 (0.961–1.046) overall and 0.993 (0.949–1.038) excluding 2022. Containing-to-subsequent ratios were 1.013 (0.960–1.068) and 1.041 (0.983–1.101). None of the three paired hourly contrasts per sample survived Holm adjustment.

Of 82,037 collision records, 9,092 were recorded on the hour and 8,335 at the half-hour (21.24% combined), consistent with possible reporting heaping. After excluding 2022, the containing-hour binary IRRs for first and second halves were 1.095 and 1.032. Their joint ratio was 0.942 (0.880–1.009); after also excluding heaped times, it was 0.987 (0.913–1.068; 51,222 collisions).

In the full sample, jointly modelled log-transformed interpolated preceding and subsequent 60-minute exposures yielded IRRs of 1.147 (1.021–1.290; Holm p=0.178) and 1.225 (1.109–1.354; Holm p=0.001342). Excluding 2022 yielded 1.123 (0.988–1.276; Holm p=0.593) and 1.271 (1.152–1.402; Holm p=0.000117). Direct preceding/subsequent ratios were 0.936 (0.771–1.136) and 0.883 (0.724–1.077); excluding heaped times as well yielded 0.898 (0.723–1.114). A nominal KSI contrast in the exclusion-2022 sample did not persist across grid covariance or heaping sensitivity. These results do not establish equivalence or a preferential causal direction.

### Proxy agreement
Valid police fine/rain records numbered 75,681; dry/wet surface records numbered 79,429. Police rain proportions in increasing ERA5 categories were 4.8%, 27.1%, 53.5%, 66.1%, 70.9% and 83.3%; wet surface proportions were 14.4%, 40.4%, 66.1%, 72.9%, 75.6% and 100%, with only 18 and 16 valid records respectively in the highest category. Same-hour rain kappa was 0.396, 0.454, 0.402 and 0.262 at thresholds 0.1, 0.2, 0.5 and 1.0 mm. Overall agreement peaked at 88.9% among these four thresholds at 0.5 mm. These metrics do not define an optimal meteorological threshold.

### Methodological experiments
In the illustrative scenario RR=1.3 and RR_trace=1, the aligned 0.5-mm exposure recovered IRR=1.300. Prior and future 0.5-mm exposures yielded 1.188 and 1.189; aligned, prior and future 0.1-mm exposures yielded 1.088, 1.080 and 1.085. Symmetric 5% and 10% misclassification rates gave mean IRRs of 1.169 and 1.112 across 20 perturbations. The results illustrate plausible attenuation under imposed assumptions; they do not quantify bias in actual observed collision associations.

## Discussion
The strongest evidence is for positive intensity-specific associations at 1–5 mm/h, not a universal wet-hour effect or a demonstrated causal temporal ordering. Persistent precipitation can make subsequent weather associated with events that occurred earlier; hourly totals combine pre-event and post-event weather, and reporting heaping compounds timing uncertainty. The minute-position analysis limits mismatch between case and comparison time but cannot recover sub-hourly rainfall. Police records provide complementary evidence that low ERA5 intensities are less often classified as rain at collision locations. This is compatible with spatial averaging, rainfall intermittency, coding practices and exposure-definition differences, not proof of systematic ERA5 error. The expected-count experiments illustrate one mechanism through which exposure definitions can affect association estimates.

Potential mechanisms include visibility, road friction, driver behaviour and pedestrian travel choices. They are not directly measured. Recorded collision counts combine pedestrian exposure volume with collision hazard; no pedestrian trip denominator is available. Consequently, neither causal per-trip effects nor prevented collision counts can be inferred. Selection of grids using 2022 affects transportability. The highest intensity category has sparse support. All extensions are post hoc sensitivity analyses rather than independent replications.

## Supplement and unresolved items
Retain the historical 3–6 h log-dose estimate IRR 0.955 (0.930–0.981), all-coefficient Holm p=0.006754, from our own results/occurrence_o5_verified.csv, run 47141517086; do not describe as reviewer-generated or causal protection. Older NOAA analyses belong in an explicitly exploratory supplement because accumulation encoding remains unresolved. Retain older severity contrasts with their actual grid/week or grid covariance labels pending whole-stratum month joint-outcome reanalysis. Do not substitute KSI occurrence coefficients for formal severity contrasts. V17.6B harmonized sensitivity results are not yet incorporated. Independent UK gauge validation, complete historical exploration inventory, joint severity month inference, reference verification, final figure rendering and declarations remain open. Preserve the previous candidate and Git history.

## Verified evidence
- Month covariance: run 48353419965, artifact 16310626269.
- Minute linkage: run 48367825754, artifact 16315113278.
- Minute models: run 48369417282, artifact 16315882066.
- Police proxy: run 48372940218, artifact 16316619337.
- Expected-count experiments: run 48373709765, artifact 16318613381.
- Historical T6: results/occurrence_o5_verified.csv, blob 367da62e5621cddcca85b2dcc8f56576721878cb.

Status: replacement core, not final submission manuscript. No formal independent gauge validation claimed.
