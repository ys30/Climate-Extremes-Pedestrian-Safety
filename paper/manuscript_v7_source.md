# Short-Term Weather Exposure and Pedestrian Safety: Temporal Stability and Outcome-Specific Associations Across Five Years in Great Britain

## Abstract
Short-term weather conditions may influence pedestrian collision frequency and injury severity through distinct pathways, yet the temporal stability of these associations remains an important empirical question. We linked police-recorded pedestrian road casualties in Great Britain during 2021–2025 to hourly ERA5 meteorology and a fixed 1991–2020 local climatology. Within a fixed 200-grid domain, conditional Poisson models examined 82,037 pedestrian collisions, including 25,529 collisions involving at least one killed or seriously injured (KSI) pedestrian. A complete-case logistic model examined recorded KSI among 80,755 casualties. Four nonoverlapping precipitation windows and five temperature and wind predictors were jointly evaluated, with grid-cluster covariance and within-model Holm correction. Immediate precipitation was associated with higher all-collision frequency (IRR 1.074, 95% CI 1.038–1.111; adjusted p=0.000514). The association persisted after excluding 2022 (IRR 1.065, 95% CI 1.023–1.110) and under all four five-year spatial covariance specifications. Immediate precipitation estimates for KSI collisions and conditional casualty severity did not pass the principal multiplicity correction. Temperature and wind associations varied across years, while precipitation-window interaction tests did not detect significant annual heterogeneity. The findings support prioritizing recent precipitation in weather-responsive pedestrian safety research, while cautioning against extrapolating short-period temperature and wind estimates. The absence of pedestrian travel exposure precludes interpretation as risk per walking trip.

Keywords: pedestrian safety; precipitation; ERA5; conditional Poisson; injury severity; temporal heterogeneity; spatial robustness.

## 1. Introduction
Walking supports accessible mobility and physical activity, but pedestrian injuries remain an important road safety concern. Meteorological conditions can modify visibility, road surface conditions, travel decisions and the interactions between pedestrians and drivers. Reviews and earlier crash studies document precipitation-related variation and antecedent-weather associations [14–16]. Observational pedestrian-count and mobile-device studies also show that weather changes walking activity [18–21], making the distinction between event frequency and exposure-normalized risk essential. The resulting number of collisions reflects both exposure to travel and the circumstances under which travel occurs. Collision frequency and injury severity conditional on a recorded collision consequently need not respond to weather in the same direction.

Previous work has examined weather and pedestrian injury severity in Great Britain [1], and linked high-resolution meteorological conditions to pedestrian crash severity and behavioural factors [2]. Research on pedestrian–vehicle collisions has also evaluated daily and lagged precipitation associations [3]. These studies establish that weather–pedestrian safety relationships are not a new research topic. More broadly, hourly time-stratified analyses of traffic casualties in Shenzhen [4] and matched-hour studies of crashes in Texas [5] demonstrate the feasibility of fine temporal exposure linkage. They motivate a closer examination of the extent to which recent and antecedent precipitation associations remain consistent across calendar years and outcome definitions.

Related British severity studies use parametric, machine-learning and random-parameter approaches [22,23]. Temporal instability is a recognized concern in accident-data analysis [17], including pedestrian injury severity specifically [26–29]. Recent studies have also jointly considered temporal instability and spatial correlation at intersections [28], and temporal variation across school and non-school zones [29]. Weather conditions also vary geographically and seasonally. An absolute temperature or wind speed may represent a common condition at one location but an unusual exposure at another. Reanalysis products such as ERA5 provide a spatially consistent meteorological record [6,7], enabling a fixed local climatological reference. Combining absolute weather values with local percentile indicators permits investigation of both continuous exposure and unusual conditions, although these predictors are not independent physical mechanisms.

This study combines three complementary pedestrian safety outcomes, four nonoverlapping precipitation windows, local climatological extremes, temporal replication and spatial covariance sensitivity within a single five-year analysis. The contribution is this integrated empirical comparison rather than a claim to introduce hourly weather linkage, lag analysis or conditional Poisson regression. We investigate whether short-term precipitation associations persist when the initial analysis year is excluded, whether the results are sensitive to spatial covariance assumptions, and whether temperature and wind associations vary across years. We additionally examine recorded injury severity under changing police reporting practices [8,9]. The analysis is observational and its principal specification was selected after exploratory work.


## 2. Methods

### 2.1 Study design and population

We conducted a retrospective observational study of pedestrian road traffic collisions and casualties recorded in Great Britain during 2021–2025. The final annual STATS19 [8] collision and casualty datasets were linked using collision identifiers, with casualty identifiers retained to distinguish multiple pedestrians injured in the same collision. Pedestrian casualties were identified using casualty type 0. A historical audit of 2016–2025 records preceded the analysis. The principal analysis used a fixed domain of 200 ERA5 grid cells selected using 2022 casualty counts, without selection on injury severity. The domain was retained across all five years to enable temporal replication under a consistent spatial sampling frame. It is not intended to represent all road environments in Great Britain. The fixed study-domain grid distribution and recorded collision counts are documented in Figure S1.

Three outcomes were investigated: the number of recorded pedestrian collisions, the number of collisions involving at least one pedestrian killed or seriously injured (KSI), and recorded KSI status among individual pedestrian casualties. The first two outcomes were analysed as counts at the grid-hour level, whereas the third was analysed at the casualty level. These outcomes describe distinct statistical estimands.

### 2.2 Meteorological exposure and climatological reference

Hourly ERA5 [6,7] meteorological data at 0.25-degree grid spacing were retrieved through the Open-Meteo historical weather interface [12]. The precipitation field includes rain, showers and snow; throughout this study precipitation denotes total precipitation, not liquid rainfall alone. Collision coordinates were assigned to the nearest analysis grid, subject to a 25-km distance limit. Local collision timestamps were interpreted in the Europe/London time zone and converted to UTC; ambiguous or nonexistent local times were excluded rather than assigned an arbitrary offset. Meteorological exposure was assigned using the UTC hour at or before the collision time. Precipitation at that timestamp represented the preceding complete hour; the exposure is not a continuously moving one-hour window ending at the exact collision minute.

A fixed 1991–2020 climatology was constructed separately for each grid cell, calendar month and UTC hour. The high-temperature and low-temperature indicators identified temperatures above the local 95th percentile and below the local 5th percentile, respectively. Extreme wind was defined as wind speed above the corresponding local 95th percentile. Continuous temperature and wind were expressed per 5 °C and 5 m/s, respectively. Because local extreme indicators enter jointly, these coefficients describe conditional slopes holding the indicator values fixed, not unconditional contrasts across an extreme threshold.

To distinguish recent precipitation from antecedent precipitation, cumulative precipitation over 1, 3, 6 and 24 hours was converted into four mutually exclusive temporal intervals (0–1, 1–3, 3–6 and 6–24 hours before the assigned UTC hour). Each interval was coded as wet if accumulated precipitation was at least 0.1 mm. All four indicators entered the same regression model. Alternative log(1 + precipitation) intensity terms and single-window specifications were considered in sensitivity analyses.

### 2.3 Collision frequency analysis

A time-stratified matched design [10,11] was used to examine the association between short-term meteorological variability and recorded collision frequency. Strata were defined by grid cell, local calendar year, month, weekday and hour of day. All eligible hours in a stratum containing at least one outcome event were retained, including collision hours and hours with zero events. Strata with zero total events for the outcome under analysis did not contribute to the conditional likelihood. Ambiguous daylight-saving hours were excluded.

Let Y_st denote the number of events in hour t of stratum s, and X_st the nine weather predictors. The conditional Poisson model is specified as log(E[Y_st]) = alpha_s + X_st' beta. Conditioning on the stratum total eliminates alpha_s, and yields a multinomial likelihood with probabilities proportional to exp(X_st' beta). Coefficients were estimated by numerical maximization of this conditional likelihood with an analytic score. Incidence rate ratios (IRRs) were calculated as exp(beta). Grid-level score aggregation provided sandwich covariance estimates, with a G/(G-1) finite-cluster multiplier and t reference distribution with G-1 degrees of freedom. KSI collision counts were analysed separately using the same matching design.

No pedestrian trip count, walking duration or distance denominator was available. The IRRs therefore describe associations with recorded event frequency over matched hours, not risk per trip or per unit walking exposure.

### 2.4 Conditional injury severity

The binary outcome was recorded fatal or serious injury versus slight injury among pedestrian casualties. The complete-case logistic model included the same nine weather terms, police-force-by-year fixed effects, urban/rural classification, age and its square, sex, an indicator for speed limits of at least 40 mph, single-carriageway status, non-daylight conditions, calendar month, sine and cosine terms for local hour, and weekend status. Records with invalid or unknown values for required categorical covariates or age outside 0–110 were excluded. Force-year groups required at least five KSI and five slight casualties. Odds ratios (ORs) were estimated with grid-cluster robust covariance.

Sensitivity analyses assessed police reporting changes [9], including injury-based reporting status, official adjusted injury severity probabilities and police-force-by-year effects. Adjusted KSI outcomes were analysed using fractional binomial models, assigning fatal casualties a value of one and other casualties their official adjusted serious-injury probability. These derived outcomes are not independent validation labels; uncertainty in the official adjustment was not propagated.

### 2.5 Temporal and spatial robustness

Temporal replication was evaluated by fitting the same model separately for each calendar year, pooling the four years excluding 2022, and pooling 2024–2025. These are retrospective temporal comparisons within the same selected spatial domain, not spatially independent validation or prospective forecasts. Annual heterogeneity was tested using fully interacted weather-by-year models, with 2022 as the reference year and four-degree-of-freedom joint Wald tests for each exposure.

Spatial covariance sensitivity, motivated by nonparametric spatial dependence estimation [25], used grid-aggregated conditional scores and Bartlett distance weights max(1-d_ij/h,0) at bandwidths of 50, 100 and 200 km, where d_ij is the great-circle distance between grid centres. Spatial HAC intervals and tests used asymptotic normal reference distributions. Covariance validity was checked before reporting. Grid-cluster inference remained the principal specification.

Exploratory diagnostics examined nonlinear wind associations using natural cubic splines in the three-year subset, and investigated the 2024 wind association using calendar-season models, matched exposure distributions and exact refits after deleting the most influential grids. These diagnostics were not used to change the principal study sample.

An additional spatial-selection sensitivity ranked all weather-matched grid cells by 2021 casualty counts. Within the original C5 domain, we compared the full 200-cell set, its intersections with the 2021 top 100 and top 200 cells, and its cells outside the 2021 top 200. All fits used 2023–2025, excluding both selection years, and retained the principal weather specification. This is a restricted-domain sensitivity analysis rather than independent spatial validation because meteorological reference-hour panels were unavailable for newly ranked cells outside C5.

### 2.6 Statistical inference and reproducibility

Pointwise 95% confidence intervals were reported. Holm adjustment was applied to the nine weather coefficients within each principal outcome model; separate families were used for exploratory precipitation-window and heterogeneity analyses. Statistical significance was assessed at adjusted p < 0.05. The specification was frozen after exploratory analyses and should not be described as preregistered confirmatory inference.

The analysis was implemented in Python using NumPy, pandas, SciPy and statsmodels, with reproducible GitHub Actions workflows. Annual cohort counts, matching checks, baseline completeness, panel hashes, numerical convergence and covariance validity were audited. Monthly and annual meteorological retrieval pipelines were compared on shared casualty records.

## 3. Results

### 3.1 Study population and meteorological alignment

The historical audit identified 200,705 pedestrian casualties during 2016–2025, of which 94,398 occurred in 2021–2025. Meteorological matching retained 94,367 (99.97%) of the five-year records. The fixed 200-grid domain contained 85,336 casualties from 82,037 distinct collisions, including 25,529 collisions involving at least one pedestrian KSI. The analytic flow is summarized in Figure S2. Complete-case screening excluded 4,581 of 85,336 casualties (5.4%) and retained 80,755 casualties, including 25,355 recorded KSI casualties (31.4%; Table 1).

Cross-pipeline meteorological alignment was exact to numerical precision: all 512,016 comparisons across six weather quantities and 85,336 shared casualty records agreed within 1e-6 in their respective units. Immediate precipitation classification showed no discrepancies. This verifies consistency between retrieval pipelines, not independent observational accuracy of ERA5.

### 3.2 Weather associations across outcomes

Immediate precipitation was associated with higher all-collision frequency (IRR 1.074, 95% CI 1.038–1.111; Holm p=0.000514), after simultaneous adjustment for three antecedent precipitation windows, temperature and wind terms (Table 2; Figure 1). No other weather coefficient in the principal all-collision model passed within-model Holm correction. The antecedent 3–6 h precipitation estimate was below unity (IRR 0.977, 95% CI 0.956–0.998), but did not retain statistical support after adjustment (Holm p=0.236).

Immediate precipitation was positively associated with KSI collision frequency at the nominal level (IRR 1.059, 95% CI 1.009–1.111), whereas the recorded casualty KSI odds ratio was below unity (OR 0.938, 95% CI 0.891–0.988). Neither passed the principal nine-term Holm correction (p=0.156 and 0.140, respectively). These contrasting estimates should not be interpreted as a formally demonstrated difference between outcomes or as evidence of a protective causal effect.

### 3.3 Temporal replication of immediate precipitation

The year-specific immediate precipitation IRRs were above unity in all five years (range 1.040–1.104; Figure 2). Excluding the original 2022 analysis year, the association remained statistically supported among 65,026 collisions (IRR 1.065, 95% CI 1.023–1.110; Holm p=0.0238). The 2024–2025 subset yielded a similar association (IRR 1.080, 95% CI 1.037–1.124; Holm p=0.00189; n=33,871). These overlapping subsets provide evidence of temporal consistency, not independent experiments.

### 3.4 Spatial covariance sensitivity

The five-year immediate precipitation association remained statistically supported with grid-cluster and spatial HAC inference at 50, 100 and 200 km (Holm p=0.000514, 0.00171, 0.00445 and 0.00196, respectively; Figure 3). In the exclusion-2022 subset, the estimated IRR remained above unity under all covariance specifications, but Holm-adjusted significance was retained only with grid clustering and the 50-km bandwidth. For KSI collisions, immediate precipitation and the 3–6 h antecedent window passed correction only under the 200-km spatial covariance specification among the tested bandwidths, indicating sensitivity of the inference.

### 3.5 Spatial-selection sensitivity

Of the 442 weather-matched cells in 2021, 99 of the top 100 and 159 of the top 200 by casualty counts were included in C5. Over 2023–2025, the immediate precipitation association with all collisions was similar in the original C5 domain (IRR 1.0725, 95% CI 1.0223–1.1252; Holm p=0.03586; n=50,576), the 99-cell top-100 intersection (IRR 1.0839, 1.0294–1.1413; Holm p=0.02286; n=44,588), and the 159-cell top-200 intersection (IRR 1.0731, 1.0220–1.1267; Holm p=0.04392; n=49,542). The 41 original-only cells contributed 1,034 collisions and yielded a less precise estimate (IRR 1.0402, 0.8393–1.2892; Holm p=1). No corresponding KSI collision estimate passed within-model correction. These overlapping samples do not constitute independent replication.

### 3.6 Annual heterogeneity

In contrast to precipitation, temperature and wind associations showed evidence of temporal heterogeneity (Figure 4). For all collisions, annual interaction tests passed Holm adjustment for absolute temperature, local hot and cold extremes, continuous wind and extreme wind. For KSI collisions, absolute temperature and continuous wind exhibited significant heterogeneity. None of the four precipitation-window interactions passed correction in either outcome model; failure to reject does not establish equivalence.

The all-collision continuous wind IRR was below unity in 2021–2023 combined (0.953), but above unity in 2024 (1.125, 95% CI 1.076–1.176). In the full five-year model, the wind estimate was close to unity (IRR 0.992, 95% CI 0.973–1.012). The 2024 KSI collision wind estimate was also above unity (IRR 1.140, 95% CI 1.048–1.239), whereas the five-year estimate did not pass multiplicity adjustment (IRR 0.972, 95% CI 0.939–1.006).

Exploratory 2024 diagnostics yielded the largest seasonal wind estimates in January, February and December (all collisions IRR 1.281; KSI collisions IRR 1.380). Both survived correction across four season-specific wind tests. Excluding the ten most influential grids retained the positive all-collision association (IRR 1.116; Holm p=9.24e-7). The corresponding KSI collision estimate remained positive (IRR 1.103) but did not pass correction. A formal seasonal interaction test was not performed.

### 3.7 Reporting and exposure specification sensitivity

In a single-window severity model controlling police-force-by-year effects, immediate precipitation was associated with lower recorded KSI odds (OR 0.928, 95% CI 0.897–0.959). A corresponding fractional binomial analysis with official adjusted KSI yielded OR 0.929 (95% CI 0.900–0.960); both passed their respective five-term Holm correction. However, the four-window principal severity model attenuated the statistical evidence, despite a similar negative direction. This indicates sensitivity to exposure specification and multiplicity rather than a robust causal severity reduction.


## 4. Discussion
### 4.1 Principal findings
Immediate precipitation was the only weather coefficient to pass the principal nine-term Holm correction in the five-year all-collision model. Its estimated association remained positive across all five annual analyses and passed correction in the four-year subset excluding 2022. Five-year spatial covariance sensitivity provided consistent support, although the exclusion-2022 subset no longer passed correction at the two larger bandwidths. This is evidence of relative stability across the tested specifications, rather than proof of invariance across locations or years.

The positive immediate precipitation estimate is qualitatively consistent with prior hourly road traffic casualty research [4] and matched-period crash studies [5]. A recent matched-hour study of commercial and general traffic in Harris County also distinguished frequency comparisons from exposure-normalized risk and reported variation across severity categories [13]. Direct numerical comparisons are inappropriate because the studies differ in road-user populations, weather thresholds, geographical support, exposure timing and statistical estimands. The present analysis separates recent precipitation from three antecedent windows; the earlier-window associations did not retain statistical support after multiplicity adjustment in the full five-year model.

### 4.2 Outcome-specific interpretation
Immediate precipitation estimates differed in direction between collision frequency and conditional casualty severity. However, the KSI collision and conditional severity coefficients did not pass the principal multiplicity correction. A comparison of their signs or significance is not a formal test of differences between outcomes. Collision-level IRRs and casualty-level ORs have different denominators and conditioning sets and cannot be multiplied to infer severe injury incidence.

Possible mechanisms include changes in visibility, surface friction, walking demand, driving behaviour and traffic speed. These were not directly measured. Conditioning on recorded casualties can also change the distribution of factors represented in the severity analysis. Consequently, a negative conditional severity estimate should not be described as a protective effect of precipitation.

### 4.3 Temporal variability of temperature and wind
Formal annual interaction tests indicated temporal heterogeneity for several temperature and wind terms. The pooled five-year continuous wind association was close to unity despite the strong positive estimate in 2024 and negative estimates in earlier years. Exploratory diagnostics indicated particularly large winter estimates in 2024, with positive all-collision associations persisting after deleting ten influential grids. This reduces concern that a small set of grids alone explains the annual estimate, but the diagnostics do not identify a causal mechanism or demonstrate seasonal effect modification.

The observed variability is consistent with the broader concern about temporal instability in accident models [17], but does not establish its origin. Annual heterogeneity may reflect changes in travel patterns, weather distributions, infrastructure, unmeasured confounding or reporting. The fixed climatology supplies a consistent definition of unusual exposure but does not itself identify climate-change effects or adaptation. Projections that assume a constant historical weather coefficient should therefore account for temporal instability.

### 4.4 Strengths and limitations
Strengths include the consistent five-year spatial domain, separation of collision and casualty outcomes, explicit nonoverlapping precipitation intervals, local climate reference, formal year interactions and covariance sensitivity. Conditional Poisson analysis provides an efficient framework for fine temporal stratification [10,11], with related extensions for multi-site analysis [24]. Independent retrieval workflows using the same ERA5 source agreed to numerical precision for shared records.

Several limitations constrain interpretation. STATS19 covers police-reported personal injury collisions on public roads, not all pedestrian incidents [8]. Severity reporting changes may affect recorded KSI; official adjustment probabilities are model-derived and their uncertainty was not propagated. The selected 200 grids are not nationally representative. Selection using 2022 casualty counts can favour high-event locations; excluding 2022 from subsequent estimation does not remove dependence on that selection year. The restricted-domain alternate-year selection sensitivity preserved the immediate precipitation association in the major overlapping subsets, but does not establish robustness in the 41 newly ranked cells outside C5 or in the full national domain. Complete-case exclusions may introduce selection bias if missing covariates are associated with weather or injury severity. ERA5 grid values may differ from street-level conditions; retrieval agreement does not validate the reanalysis against independent observations. The precipitation field includes solid as well as liquid precipitation [12], so it cannot isolate liquid rainfall effects. No walking exposure denominator is available, and weather-related changes in walking activity documented elsewhere [18–21] illustrate why matched-hour event frequency cannot identify per-trip risk. Time-varying traffic or pedestrian demand may confound associations. The principal specification was selected after exploratory analysis; multiplicity correction within a model does not correct every analytical choice made during development. Temporal replication is retrospective, overlaps across subsets, and uses the same selected grids. Spatial HAC inference is asymptotic and bandwidth dependent.

### 4.5 Implications
The results motivate evaluation of short-term precipitation information in pedestrian safety monitoring and planning. They do not establish the effectiveness of a warning system or any specific intervention. Future work should integrate pedestrian counts, traffic volume, finer-scale meteorological observations and external spatial validation before evaluating weather-responsive interventions or projecting future climate impacts.

## 5. Conclusion
Recent precipitation was positively associated with recorded pedestrian collision frequency in the selected five-year Great Britain domain. The association persisted across temporal replication subsets and five-year spatial covariance specifications, whereas evidence for conditional severity and KSI collision frequency was weaker and specification dependent. Temperature and wind associations showed annual heterogeneity. These findings emphasize the importance of distinct outcome definitions and temporal robustness when evaluating weather-related pedestrian safety. They do not establish causal effects, per-trip risk or future climate impacts.


## References (working identifiers; full metadata pending)
[1] Analyzing pedestrian crash injury severity under different weather conditions. https://doi.org/10.1080/15389588.2016.1207762
[2] Diagnostic analysis of the effects of weather condition on pedestrian crash severity. https://doi.org/10.1016/j.aap.2018.10.017
[3] Daily and Latent Lagged Effects of Rainfall on Pedestrian–Vehicle Collisions. https://doi.org/10.1175/WCAS-D-19-0065.1
[4] Effects of hourly precipitation and temperature on road traffic casualties in Shenzhen, China (2010–2016): A time-stratified case-crossover study. https://doi.org/10.1016/j.scitotenv.2020.137482
[5] Relative crash risk and road safety during rainfall in Texas from 2006 to 2021. https://doi.org/10.1038/s41598-025-20760-w
[6] Hersbach et al. (2020). The ERA5 global reanalysis. https://doi.org/10.1002/qj.3803
[7] Soci et al. (2024). The ERA5 global reanalysis from 1940 to 2022. https://doi.org/10.1002/qj.4803
[8] Department for Transport (2026). Road safety open data. Final annual data through 2025; catalogue updated 26 November 2026. Accessed 5 December 2026. https://www.gov.uk/government/statistical-data-sets/road-safety-open-data
[9] Department for Transport. Road safety data and statistics: STATS19 review update and future plans. Accessed 5 December 2026. https://www.gov.uk/government/publications/road-safety-statistics-stats19-review-update-and-future-development-roadmap/road-safety-data-and-statistics-stats19-review-update-and-future-plans
[10] Armstrong, Gasparrini and Tobias (2014). Conditional Poisson models: a flexible alternative to conditional logistic case cross-over analysis. https://doi.org/10.1186/1471-2288-14-122
[11] Time-stratified case-crossover studies for aggregated data in environmental epidemiology: a tutorial. https://doi.org/10.1093/ije/dyae020
[12] Open-Meteo. Historical Weather API. Accessed 5 December 2026. https://open-meteo.com/en/docs/historical-weather-api

[13] Rainfall as a Shared Environmental and Occupational Road Hazard: Wet-Weather Crash Risk for Commercial and General Traffic in Harris County, Texas, 2006–2021. https://doi.org/10.3390/environments13100570

[14] Qiu L, Nixon WA (2008). Effects of adverse weather on traffic crashes: systematic review and meta-analysis. https://doi.org/10.3141/2055-16
[15] Eisenberg D (2004). The mixed effects of precipitation on traffic crashes. https://doi.org/10.1016/S0001-4575(03)00085-X
[16] Urban road crashes and weather conditions: untangling the effects (2019). https://doi.org/10.3390/su11113176
[17] Mannering F (2018). Temporal instability and the analysis of highway accident data. https://doi.org/10.1016/j.amar.2017.10.002
[18] The effects of weather on walking rates in nine cities. https://doi.org/10.1177/0013916511409033
[19] Assessing impact of weather and season on pedestrian traffic volumes. https://doi.org/10.3141/2140-04
[20] Effect of weather on pedestrian trip count and duration: city-scale evaluations using mobile phone application data (2017). https://doi.org/10.1016/j.pmedr.2017.07.002
[21] Investigation of weather impacts on pedestrian volumes (2016). https://doi.org/10.1016/j.trpro.2016.05.047
[22] Parametric and non-parametric analyses for pedestrian crash severity prediction in Great Britain (2022). https://doi.org/10.3390/su14063188
[23] Analysis of pedestrian accident injury-severities at road junctions and crossings using an advanced random parameter modelling framework: the case of Scotland (2022). https://doi.org/10.1016/j.aap.2022.106610
[24] Conditional Poisson regression with random effects for the analysis of multi-site time series studies (2023). https://doi.org/10.1097/EDE.0000000000001664
[25] Conley TG (1999). GMM estimation with cross sectional dependence. https://doi.org/10.1016/S0304-4076(98)00084-0

[26] Temporal stability of pedestrian injury severity in pedestrian-vehicle crashes: New insights from random parameter logit model with heterogeneity in means and variances. https://doi.org/10.1016/j.amar.2021.100184
[27] Analysis of pedestrian accident severity by considering temporal instability and heterogeneity. https://doi.org/10.1016/j.heliyon.2024.e32013

[28] Joint analysis on pedestrian injury severity across vehicle movements at intersections: Addressing temporal instability and spatial correlations. https://doi.org/10.1016/j.amar.2025.100406
[29] Temporal instability in pedestrian injury severity: evidence from school and non-school zones using street-level imagery. https://doi.org/10.1080/17457300.2026.2742151

## Declarations (author completion required)
Author affiliations, contributions, funding, competing interests, ethics determination, data availability and AI-use disclosures must be confirmed by the authors before submission.
