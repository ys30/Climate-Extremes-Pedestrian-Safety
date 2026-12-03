# Weather Exposure and Pedestrian Safety: Temporal Stability and Outcome-Specific Associations Across Five Years in Great Britain

Draft Methods and Results, V10.2. References to be verified and inserted before submission. This draft is based on the frozen historical analysis, not a preregistered study.

## 2. Methods

### 2.1 Study design and population

We conducted a retrospective observational study of pedestrian road traffic collisions and casualties recorded in Great Britain during 2021–2025. The STATS19 collision and casualty datasets were linked using collision identifiers, with casualty identifiers retained to distinguish multiple pedestrians injured in the same collision. Pedestrian casualties were identified using casualty type 0. A historical audit of 2016–2025 records preceded the analysis. The principal analysis used a fixed domain of 200 ERA5 grid cells selected using 2022 casualty counts, without selection on injury severity. The domain was retained across all five years to enable temporal replication under a consistent spatial sampling frame. It is not intended to represent all road environments in Great Britain.

Three outcomes were investigated: the number of recorded pedestrian collisions, the number of collisions involving at least one pedestrian killed or seriously injured (KSI), and recorded KSI status among individual pedestrian casualties. The first two outcomes were analysed at the collision-hour level, whereas the third was analysed at the casualty level. These outcomes describe distinct statistical estimands.

### 2.2 Meteorological exposure and climatological reference

Hourly ERA5 meteorological data at 0.25-degree grid spacing were retrieved through the Open-Meteo historical weather interface. Collision coordinates were assigned to the nearest analysis grid, subject to a 25-km distance limit. Local collision timestamps were interpreted in the Europe/London time zone and converted to UTC; ambiguous or nonexistent local times were excluded rather than assigned an arbitrary offset. Meteorological exposure was assigned using the UTC hour at or before the collision time. Precipitation at that timestamp represented the preceding complete hour.

A fixed 1991–2020 climatology was constructed separately for each grid cell, calendar month and UTC hour. The high-temperature and low-temperature indicators identified temperatures above the local 95th percentile and below the local 5th percentile, respectively. Extreme wind was defined as wind speed above the corresponding local 95th percentile. Continuous temperature and wind were expressed per 5 °C and 5 m/s, respectively.

To distinguish recent rainfall from antecedent rainfall, cumulative precipitation over 1, 3, 6 and 24 hours was converted into four mutually exclusive temporal intervals (0–1, 1–3, 3–6 and 6–24 hours before the assigned UTC hour). Each interval was coded as wet if accumulated precipitation was at least 0.1 mm. All four indicators entered the same regression model. Alternative log(1 + precipitation) intensity terms and single-window specifications were considered in sensitivity analyses.

### 2.3 Collision frequency analysis

A time-stratified matched design was used to examine the association between short-term meteorological variability and recorded collision frequency. Strata were defined by grid cell, local calendar year, month, weekday and hour of day. All eligible hours in a stratum containing at least one outcome event were retained, including collision hours and hours with zero events. Strata with zero total events for the outcome under analysis did not contribute to the conditional likelihood. Ambiguous daylight-saving hours were excluded.

Let Y_st denote the number of events in hour t of stratum s, and X_st the nine weather predictors. The conditional Poisson model is specified as log(E[Y_st]) = alpha_s + X_st' beta. Conditioning on the stratum total eliminates alpha_s, and yields a multinomial likelihood with probabilities proportional to exp(X_st' beta). Coefficients were estimated by numerical maximization of this conditional likelihood with an analytic score. Incidence rate ratios (IRRs) were calculated as exp(beta). Grid-level score aggregation provided sandwich covariance estimates, with a G/(G-1) finite-cluster multiplier and t reference distribution with G-1 degrees of freedom. KSI collision counts were analysed separately using the same matching design.

No pedestrian trip count, walking duration or distance denominator was available. The IRRs therefore describe associations with recorded event frequency over matched hours, not risk per trip or per unit walking exposure.

### 2.4 Conditional injury severity

The binary outcome was recorded fatal or serious injury versus slight injury among pedestrian casualties. The complete-case logistic model included the same nine weather terms, police-force-by-year fixed effects, urban/rural classification, age and its square, sex, an indicator for speed limits of at least 40 mph, single-carriageway status, non-daylight conditions, calendar month, sine and cosine terms for local hour, and weekend status. Records with invalid or unknown values for required categorical covariates or age outside 0–110 were excluded. Force-year groups required at least five KSI and five slight casualties. Odds ratios (ORs) were estimated with grid-cluster robust covariance.

Sensitivity analyses assessed police reporting changes, including injury-based reporting status, official adjusted injury severity probabilities and police-force-by-year effects. Adjusted KSI outcomes were analysed using fractional binomial models, assigning fatal casualties a value of one and other casualties their official adjusted serious-injury probability. These derived outcomes are not independent validation labels; uncertainty in the official adjustment was not propagated.

### 2.5 Temporal and spatial robustness

Temporal replication was evaluated by fitting the same model separately for each calendar year, pooling the four years excluding 2022, and pooling 2024–2025. These are retrospective temporal comparisons within the same selected spatial domain, not spatially independent validation or prospective forecasts. Annual heterogeneity was tested using fully interacted weather-by-year models, with 2022 as the reference year and four-degree-of-freedom joint Wald tests for each exposure.

Spatial covariance sensitivity used grid-aggregated conditional scores and Bartlett distance weights max(1-d_ij/h,0) at bandwidths of 50, 100 and 200 km, where d_ij is the great-circle distance between grid centres. Spatial HAC intervals and tests used asymptotic normal reference distributions. Covariance validity was checked before reporting. Grid-cluster inference remained the principal specification.

Exploratory diagnostics examined nonlinear wind associations using natural cubic splines in the three-year subset, and investigated the 2024 wind association using calendar-season models, matched exposure distributions and exact refits after deleting the most influential grids. These diagnostics were not used to change the principal study sample.

### 2.6 Statistical inference and reproducibility

Pointwise 95% confidence intervals were reported. Holm adjustment was applied to the nine weather coefficients within each principal outcome model; separate families were used for exploratory rainfall-window and heterogeneity analyses. Statistical significance was assessed at adjusted p < 0.05. The specification was frozen after exploratory analyses and should not be described as preregistered confirmatory inference.

The analysis was implemented in Python using NumPy, pandas, SciPy and statsmodels, with reproducible GitHub Actions workflows. Annual cohort counts, matching checks, baseline completeness, panel hashes, numerical convergence and covariance validity were audited. Monthly and annual meteorological retrieval pipelines were compared on shared casualty records.

## 3. Results

### 3.1 Study population and meteorological alignment

The historical audit identified 200,705 pedestrian casualties during 2016–2025, of which 94,398 occurred in 2021–2025. Meteorological matching retained 94,367 (99.97%) of the five-year records. The fixed 200-grid domain contained 85,336 casualties from 82,037 distinct collisions, including 25,529 collisions involving at least one pedestrian KSI. Complete-case screening retained 80,755 casualties, including 25,355 recorded KSI casualties (31.4%; Table 1).

Cross-pipeline meteorological alignment was exact to numerical precision: all 512,016 comparisons across six weather quantities and 85,336 shared casualty records agreed within 1e-6 in their respective units. Immediate rainfall classification showed no discrepancies. This verifies consistency between retrieval pipelines, not independent observational accuracy of ERA5.

### 3.2 Weather associations across outcomes

Immediate rainfall was associated with higher all-collision frequency (IRR 1.074, 95% CI 1.038–1.111; Holm p=0.000514), after simultaneous adjustment for three antecedent precipitation windows, temperature and wind terms (Table 2; Figure 1). No other weather coefficient in the principal all-collision model passed within-model Holm correction. The antecedent 3–6 h rainfall estimate was below unity (IRR 0.977, 95% CI 0.956–0.998), but did not retain statistical support after adjustment (Holm p=0.236).

Immediate rainfall was positively associated with KSI collision frequency at the nominal level (IRR 1.059, 95% CI 1.009–1.111), whereas the recorded casualty KSI odds ratio was below unity (OR 0.938, 95% CI 0.891–0.988). Neither passed the principal nine-term Holm correction (p=0.156 and 0.140, respectively). These contrasting estimates should not be interpreted as a formally demonstrated difference between outcomes or as evidence of a protective causal effect.

### 3.3 Temporal replication of immediate rainfall

The year-specific immediate rainfall IRRs were above unity in all five years (range 1.040–1.104; Figure 2). Excluding the original 2022 analysis year, the association remained statistically supported among 65,026 collisions (IRR 1.065, 95% CI 1.023–1.110; Holm p=0.0238). The 2024–2025 subset yielded a similar association (IRR 1.080, 95% CI 1.037–1.124; Holm p=0.00189; n=33,871). These overlapping subsets provide evidence of temporal consistency, not independent experiments.

### 3.4 Spatial covariance sensitivity

The five-year immediate rainfall association remained statistically supported with grid-cluster and spatial HAC inference at 50, 100 and 200 km (Holm p=0.000514, 0.00171, 0.00445 and 0.00196, respectively; Figure 3). In the exclusion-2022 subset, the estimated IRR remained above unity under all covariance specifications, but Holm-adjusted significance was retained only with grid clustering and the 50-km bandwidth. For KSI collisions, immediate rainfall and the 3–6 h antecedent window passed correction only under the 200-km spatial covariance specification among the tested bandwidths, indicating sensitivity of the inference.

### 3.5 Annual heterogeneity

In contrast to rainfall, temperature and wind associations showed evidence of temporal heterogeneity (Figure 4). For all collisions, annual interaction tests passed Holm adjustment for absolute temperature, local hot and cold extremes, continuous wind and extreme wind. For KSI collisions, absolute temperature and continuous wind exhibited significant heterogeneity. None of the four rainfall-window interactions passed correction in either outcome model; failure to reject does not establish equivalence.

The all-collision continuous wind IRR was below unity in 2021–2023 combined (0.953), but above unity in 2024 (1.125, 95% CI 1.076–1.176). In the full five-year model, the wind estimate was close to unity (IRR 0.992, 95% CI 0.973–1.012). The 2024 KSI collision wind estimate was also above unity (IRR 1.140, 95% CI 1.048–1.239), whereas the five-year estimate did not pass multiplicity adjustment (IRR 0.972, 95% CI 0.939–1.006).

Exploratory 2024 diagnostics yielded the largest seasonal wind estimates in January, February and December (all collisions IRR 1.281; KSI collisions IRR 1.380). Both survived correction across four season-specific wind tests. Excluding the ten most influential grids retained the positive all-collision association (IRR 1.116; Holm p=9.24e-7). The corresponding KSI collision estimate remained positive (IRR 1.103) but did not pass correction. A formal seasonal interaction test was not performed.

### 3.6 Reporting and exposure specification sensitivity

In a single-window severity model controlling police-force-by-year effects, immediate rainfall was associated with lower recorded KSI odds (OR 0.928, 95% CI 0.897–0.959). A corresponding fractional binomial analysis with official adjusted KSI yielded OR 0.929 (95% CI 0.900–0.960); both passed their respective five-term Holm correction. However, the four-window principal severity model attenuated the statistical evidence, despite a similar negative direction. This indicates sensitivity to exposure specification and multiplicity rather than a robust causal severity reduction.

## Drafting notes
- Verify citations for STATS19 data guide, official injury adjustment, ERA5 and Open-Meteo, time-stratified conditional Poisson methods, spatial HAC and Holm adjustment.
- Check source implementation and data-provider precipitation timestamp convention before submission.
- Add full supplementary model tables and archived input manifest. Do not report future climate impacts from the current historical analysis.
- No target journal has been selected; section numbering and reference style are provisional.
