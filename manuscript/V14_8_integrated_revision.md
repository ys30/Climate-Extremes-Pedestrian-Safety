# V14.2 revision sections — working draft

## Proposed title
Temporal Alignment and Dose–Response Associations of Precipitation with Pedestrian Collisions in Great Britain: A Five-Year Matched Analysis

## Abstract
Hourly precipitation exposure can be sensitive to the alignment of accumulation intervals with collision timestamps. We examined 82,037 recorded pedestrian collisions in 200 selected grid cells in Great Britain during 2021–2025 using matched hourly strata and conditional Poisson regression. We compared precipitation during the collision-containing hour with preceding accumulation windows, evaluated intensity-specific associations, excluded the year used for spatial domain selection (2022), and examined subsequent-hour precipitation as a temporal diagnostic. In models with historical precipitation and meteorological covariates, precipitation of at least 0.1 mm during the collision-containing hour was associated with a higher recorded collision occurrence rate (IRR 1.061, 95% CI 1.029–1.093); the association persisted after excluding 2022 (1.077, 1.038–1.118). With subsequent-hour intensity additionally included, IRRs for 0.5–1, 1–2 and 2–5 mm/h were 1.095, 1.244 and 1.329, respectively, and all survived within-model Holm adjustment. Exploratory station-based comparisons yielded positive associations but were limited by unresolved precipitation encoding semantics. These results demonstrate sensitivity to exposure timing and support an intensity-dependent association within the observed range. Because hourly exposure includes precipitation after the collision and pedestrian activity denominators were unavailable, the estimates should not be interpreted as causal per-trip risks.

## Methods — replacement sections
### Study population and estimand
The analysis concerns recorded pedestrian collision counts, not individual casualties or injury probability conditional on collision. The selected spatial domain comprises 200 grids chosen using 2022 counts; therefore analyses excluding 2022 are temporal sensitivity analyses within a selected domain rather than independent geographic validation. The 2021–2025 collision totals were 14,450, 17,011, 16,705, 16,657 and 17,214, respectively. Of 82,037 collisions, 25,529 were KSI collisions. The conditional Poisson model conditions on total counts within grid, local calendar month, weekday and hour strata, separated by year. The estimand is relative recorded collision occurrence within matched hours; no pedestrian volume offset was available.

### Precipitation alignment
ERA5 hourly precipitation was obtained with explicit accumulation-window alignment. Let h denote the UTC hour containing a collision. The original immediate exposure represented the completed interval preceding h. The revised collision-containing exposure covers [h,h+1h), the preceding exposure [h-1h,h), and the strictly subsequent exposure [h+1h,h+2h). Historical nonoverlapping windows additionally cover 1–3, 3–6 and 6–24 hours before h. The containing-hour measurement includes post-collision precipitation and is not a strictly antecedent exposure. A wet interval was defined by precipitation of at least 0.1 mm. The revised model retains prior disjoint windows rather than shifting all cumulative boundaries. Local time matching and UTC weather alignment were separated; ambiguous DST hours were excluded by the reconstruction with collision count checks.

### Statistical models
The conditional likelihood allocates each stratum's observed collision count across its matched hours according to exponentiated linear predictors normalized within the stratum. Covariates include temperature, hot/cold indicators, wind speed, extreme wind and historical precipitation. Binary models compare preceding-hour, containing-hour and joint historical exposures. Subsequent-hour precipitation is a temporal diagnostic, not a guaranteed valid causal negative control because weather persists across hours. Intensity categories are <0.1 (reference), 0.1–<0.5, 0.5–<1, 1–<2, 2–<5 and >=5 mm/h. A supplementary piecewise-linear log(1+precipitation) specification uses knots at 0.5 and 2 mm/h. Cutoffs were fixed before the corresponding runs, but after inspection of the binary results; the extensions are not prospectively preregistered.

Grid-clustered and grid-by-UTC-date/week two-way sandwich estimates were calculated using probability-centred conditional score contributions. Invalid covariance matrices were flagged rather than repaired silently. These score allocations are sensitivity estimates because conditional strata span multiple dates. Pointwise 95% intervals and within-model Holm-adjusted p-values are reported. Current-versus-subsequent intensity coefficient contrasts use the joint covariance matrix and Holm adjustment across five contrasts. This is not a global correction across all specifications.

### Station sensitivity
For 2024, NOAA station data were matched by nearest eligible station within 10, 20 or 30 km, with at least 70% yearly candidate hourly coverage. The strict condition-9 rule excluded every positive observation in the audit. All 84,683 positive one-hour field records used condition 3, whose documented accumulation-start meaning raises unresolved interpretation concerns. Accordingly, the condition-3-plus-9 analysis is explicitly exploratory. No missing value was assigned zero, and duplicate conflicting amounts were excluded. Timestamp offsets from -2 to +2 hours were compared on common complete records. For regression, only complete matched strata were retained; ERA5 and NOAA containing-hour indicators were compared on identical observations while historical and subsequent precipitation controls remained ERA5. This is a partial exposure replacement, not a wholly independent meteorological model.

## Results — replacement sections
### Timing and annual sensitivity
The revised disjoint-window model yielded containing-hour IRR 1.060522 (95% CI 1.029217–1.092779; Holm p=0.001490). Excluding 2022 yielded 1.077028 (1.037881–1.117652; Holm p=0.001075). Preceding-hour IRRs were 1.034834 and 1.016412 respectively, neither surviving adjustment. With subsequent-hour precipitation included, containing-hour IRRs were 1.042288 (Holm p=0.080960) and 1.063154 (Holm p=0.007669). Subsequent-hour IRRs were 1.029242 and 1.021558; neither survived adjustment. These are specification-specific results, not evidence that subsequent precipitation has no association.

### Intensity and temporal contrasts
With subsequent-hour intensity included, full-sample containing-hour IRRs for 0.5–<1, 1–<2 and 2–<5 mm/h were 1.094700 (1.041872–1.150207), 1.244422 (1.158946–1.336203) and 1.329422 (1.205613–1.465947). Corresponding estimates excluding 2022 were 1.098357, 1.268414 and 1.365024. All six passed within-model Holm correction. At >=5 mm/h there were only 51 matched hours, 18 collisions and 32 grids in the full sample; no downturn or threshold is established. In the 1–<2 mm/h category, current-to-subsequent IRR ratios were 1.156330 (1.038039–1.288102; Holm p=0.042970) and 1.182415 (1.042563–1.341028; Holm p=0.046697) after excluding 2022. Other categories did not pass the five-contrast Holm adjustment. For KSI collision occurrence, adjusted-for-future IRRs in the 1–<2 and 2–<5 mm/h categories were 1.245457 and 1.444938 (full sample), both surviving Holm adjustment; these are not conditional injury-severity estimates.

### Exploratory station comparison
At 30 km, 48,446 paired hours across 161 grids and 68 stations included 13,001 collisions. Pearson r=0.537 and Spearman r=0.509; wet/dry agreement was 80.66%, but ERA5 and NOAA wet fractions differed (26.68% versus 11.78%). Zero offset had the largest Pearson correlation among five offsets at each distance, without a formal uncertainty test of differences. Complete-stratum regression retained 9,846 collisions (59.1% of the 2024 total) at 30 km. With grid/week two-way covariance, ERA5 full-sample, ERA5 matched and NOAA matched IRRs were 1.128230, 1.112914 and 1.258885, respectively. The NOAA interval was 1.130266–1.402140 (Holm p=0.000866). KSI NOAA IRR was 1.325868 (1.135757–1.547800; Holm p=0.006548). These positive associations do not resolve the coding issue, establish superiority of NOAA, or establish a statistically significant difference between products.

## Discussion — replacement sections
The main contribution is that accumulation-window alignment changes the estimated association of precipitation with recorded pedestrian collisions. A containing-hour association persisted after excluding the spatial selection year, and intensity-specific estimates remained positive after including subsequent-hour intensity. The moderate-intensity current-versus-future contrast provides limited temporal-specificity evidence; it was close to the multiplicity-adjusted threshold and does not generalize across intensity categories or KSI contrasts.

Several limitations constrain interpretation. The containing hour is not entirely antecedent to the collision. Weather persistence complicates subsequent-hour diagnostics. Pedestrian activity, route choices and exposure duration are unobserved; therefore occurrence counts combine behavioral exposure and hazard processes. Selection of grids using 2022 may affect transportability even when that year is omitted. Station and grid precipitation measure different spatial supports; NOAA condition coding is unresolved, and retaining complete strata may select particular meteorological or geographic settings. The station comparison should remain exploratory until an independently documented hourly gauge product is evaluated. Extreme intensity support is sparse. Multiple models are sensitivity analyses rather than independent replications. Spatial HAC, calendar, threshold and low-temperature sensitivity results are reported in the V14.8 additional results below. Formal independent gauge validation and coastal sensitivity remain unresolved.

## Evidence ledger
- Timing reconstruction: Actions 47577750789.
- Binary and annual models: 47607157176 / artifact 15969990576.
- Dose-response: 47607761449 / artifact 15970200508.
- Future intensity and contrasts: 47608738489 / artifact 15969818700.
- NOAA flag audit: 47689566777 / artifact 16004244775.
- NOAA offset comparison: 47692298167 / artifact 16005343877.
- Complete-stratum regression: 47694122761 / artifact 16007161868.
- Figure generation: 47695941789 / artifact 16007454782 (workflow succeeded; visual QC pending).

Status: replacement sections, not a complete submission-ready manuscript. Original manuscript and reviewer numbering require reconciliation. No claims of formal external validation, causal effects, or finished review response.


## V14.8 additional sensitivity results — verified through V14.7E

### Robustness to spatial covariance and calendar restrictions
Using grid-aggregated conditional scores with a Bartlett distance kernel, the three focal precipitation categories (0.5–<1, 1–<2 and 2–<5 mm/h) survived within-model Holm correction at each of 50, 100 and 200 km in both the full and exclusion-2022 samples. In the latter sample, the 100-km intervals were 1.041913–1.157859, 1.181018–1.362278 and 1.271818–1.465060, respectively. These covariance sensitivity calculations do not provide independent replications. The moderate-intensity current-versus-subsequent contrast did not survive correction under every covariance setting (full-sample 50-km Holm p=0.076449; excluding 2022, grid-clustered p=0.052638). Temporal specificity is therefore suggestive rather than universally robust.

Calendar restrictions were applied to case and comparison hours alike, with conditional totals recomputed after filtering. Across nine calendar specifications, all 27 focal intensity coefficients for all collisions survived their respective within-model Holm adjustment (grid/week covariance). In the more exact protocol-specified exclusion of January–July 2021, 2022 and selected Christmas/New Year/Easter windows, 56,380 collisions remained. The three IRRs were 1.125226 (1.057099–1.197744), 1.266537 (1.137892–1.409727), and 1.453898 (1.292072–1.635991). The corresponding binary 0.1-mm estimate did not survive adjustment (Holm p=0.060334). These calendar restrictions are proxies, not geographically resolved lockdown or school-holiday indicators.

### Threshold and low-temperature sensitivity
With the current and subsequent-hour binary exposure thresholds jointly varied from 0.1 to 0.2, 0.5 and 1.0 mm, the full-sample current-hour IRRs were 1.042288, 1.095431, 1.139102 and 1.226622. The three higher thresholds survived correction. Excluding 2022, all four estimates survived correction (IRRs 1.063154, 1.109598, 1.128743 and 1.240622). These thresholds change the exposed and reference groups and should not be interpreted as a continuous dose contrast.

Absolute temperature exclusions at 0, 2 and 5 degrees Celsius retained positive focal intensity associations, with all nine exclusion-2022 coefficients surviving within-model Holm adjustment. Restricting to temperatures above 5 degrees Celsius and excluding 2022 retained 56,504 collisions and yielded IRRs 1.107445, 1.266616 and 1.392489. Temperature is measured at the hourly boundary; this is not a direct rain/snow or road-ice classification.

### Severity-group contrasts
We fitted separate conditional occurrence models for mutually exclusive KSI (25,529) and non-KSI (56,508) outcomes. A joint sandwich covariance constructed from aligned hourly conditional scores retained cross-outcome estimator dependence. The full-sample binary current-hour IRR ratio (KSI/non-KSI) was 1.012102 (0.944936–1.084042; p=0.730117) under grid/week clustering. Ratios excluding 2022 and 2023 were 1.018106 and 1.007335 (p=0.663917 and 0.834957). Five-degree-of-freedom joint current-intensity Wald tests with grid clustering yielded p=0.423696, 0.383111 and 0.413426 for the three samples. The corresponding two-way joint covariance matrices failed validity checks and were not repaired. We found insufficient evidence of differential associations; equivalence and causal effects on injury severity are not established.

### Temperature influence
In the corrected binary model, the full-sample temperature IRR per 5 degrees Celsius was 1.015796 (0.985319–1.047217); excluding 2025 gave 0.986007 (0.958126–1.014700). The 2025-only estimate was 1.129262 (1.037610–1.229008; Holm p=0.063059). The 2025 winter subset gave IRR 1.399072 but had only 14 week clusters. Seasonal and annual estimates are exploratory, with no across-season joint test or global multiplicity adjustment. Some intensity models lacked valid estimates. Temperature findings should not be interpreted as evidence of climate-change attribution.

### Further limitations and reproducibility
The V14.5 numerical freeze audit passed 188 checks across repeated coefficients, confidence intervals, contrasts and matched sample sizes. It predates the final threshold, severity and temperature runs; those are not covered by the 188 checks. Coastal sensitivity remains pending after a geometry-processing failure and repair. No formal independent gauge validation or original manuscript-wide literature verification is claimed. The original reviewer letter still requires reconciliation.

### New evidence ledger
- Spatial HAC: 47702785355 / artifact 16009683696.
- Calendar sensitivity: 47740496126 / artifact 16025019611.
- Numerical freeze: 47741912734 / artifact 16026517846.
- Threshold, temperature exclusion, Jan–July: 47760715254 / artifact 16033992291.
- KSI contrasts: 47767790008 / artifact 16037695403.
- Temperature influence: 47774167720 / artifact 16040082140.
- Coastal sensitivity: original run 47857269732 failed; corrected workflow commit 922f48918412754db42d898abf6cedd7e3a06957 pending verification.
