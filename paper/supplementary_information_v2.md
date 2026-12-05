# Supplementary Information — V2

Companion to paper/manuscript_v5.md. Tables below identify archived numerical results; CSVs retain full precision. The supplementary analyses are exploratory unless otherwise specified.

## S1. Data quality and cohort construction
- STATS19 historical audit: 200,705 pedestrian casualties (2016–2025), including 94,398 in 2021–2025.
- Weather-matched: 94,367 (31 excluded); fixed 200-grid C5 domain: 85,336 casualties, 82,037 unique collisions.
- Severity complete cases: 80,755 (25,355 recorded KSI); sequential exclusions: area 0, age 2,079, sex 260, speed 1, road type 2,237, light 4 (4,581 total).
- KSI collisions: 25,529.
- Sources: [annual audit](../results/annual_summary_verified.csv), [2021–2023 matching](../results/era5_2021_2023_monthly_verified.csv), [2024–2025 matching](../results/era5_2024_2025_monthly_verified.csv).
- Official codebook audit: run 46720538741. Historical data audit and cohort construction are not evidence of national representativeness.

## S2. Fixed local climatology
200 ERA5 cells × 30 years (1991–2020); 52,598,400 grid-hours; 57,600 grid-month-UTC-hour bins. Three meteorological variables give 157,795,200 values. Baseline run 46504750873; archived cohort manifest run 46716935063. These large inputs remain in time-limited Actions artifacts; permanent deposit is pending.

## S3. Cross-pipeline weather alignment
85,336 shared casualties × six quantities = 512,016 comparisons, zero differences exceeding 1e-6; zero immediate precipitation classification disagreements. Maximum absolute difference 1.42e-14 (24 h precipitation).
Table S1: [full alignment audit](../results/c5_exposure_alignment_verified.csv), run 47179763343. Both pipelines use the same ERA5 source.

## S4. Occurrence models
Table S2: [48 five-year model fits, 384 coefficient records](../results/occurrence_o5_verified.csv), run 47141517086. Includes annual, pooled, exclusion-2022 and later-year fits; binary disjoint precipitation, dose and single-window specifications. IRRs use conditional Poisson likelihood.
Table S3: [earlier three-year models](../results/occurrence_o4_verified.csv), run 47037289744. Earlier estimates are not independent replications of the final pooled estimates.
Table S4: [O2 corrected likelihood estimates](../results/occurrence_o2_corrected_verified.csv), run 46774311762. Supersedes initial O2 covariance mismatch.
Table S5: [O2 precipitation-window sensitivity](../results/occurrence_o2_extended_verified.csv) and [disjoint window sensitivity](../results/occurrence_disjoint_rain_verified.csv).
Table S6: [O3 one-year 200-grid results](../results/occurrence_o3_verified.csv).

## S5. Severity model sensitivity
Table S7: [eight five-year disjoint-window severity models](../results/c5_severity_disjoint_rain_verified.csv), run 47156568119.
Table S8: [reporting, fractional adjusted KSI and aligned-domain models](../results/c5_reporting_adjusted_aligned_verified.csv), runs 46960118872, 46961813579, 46963256719.
Official adjusted KSI probabilities are model-derived; adjustment uncertainty was not propagated. Single-window and disjoint-window models use different multiplicity families and are not directly interchangeable.
Table S9: [five-year temperature associations](../results/cross_year_c5_five_year_verified.csv), [space-time scale sensitivity](../results/cross_year_c5_space_time_verified.csv), [wind sensitivity](../results/cross_year_c5_wind_verified.csv).

## S6. Temporal heterogeneity and spatial covariance
Table S10: [five-year annual interaction tests](../results/occurrence_o5_heterogeneity_verified.csv), 18 tests, run 47176897515.
Table S11: [five-year spatial HAC](../results/occurrence_o5_spatial_hac_verified.csv), 144 estimates across 16 covariance configurations, same run.
Table S12: [three-year heterogeneity](../results/occurrence_o4_heterogeneity_verified.csv) and [spatial HAC](../results/occurrence_o4_spatial_hac_verified.csv).
Failure to reject a year interaction is not evidence of equivalence; spatial covariance bandwidth sensitivity must be reported without selecting the most favourable result.

## S7. Exploratory wind diagnostics
Table S13: [three-year natural cubic spline contrasts](../results/occurrence_o4_wind_spline_verified.csv), 28 contrasts; no significant nonlinearity tests after Holm correction.
Table S14: [2024 wind diagnostic fits](../results/occurrence_o5_wind_audit_verified.csv), 16 fits; [complete diagnostic JSON](../results/occurrence_o5_wind_audit_verified.json), run 47193689057. Calendar winter includes January, February and December of 2024. Season-specific significance does not establish a season interaction. Influence-ranked deletions are not primary sample selection.

## S8. Reproducibility and remaining deposit requirements
Main 27 estimates: [three-outcome table](../results/c5_three_outcomes_main_verified.csv). Principal specification: [freeze candidate](../docs/historical_analysis_freeze_v10.md). Figure generation: ../src/make_paper_figures.py.
Outstanding: permanent deposit of permitted input datasets, complete environment lock and source manifest, final bibliography, figure visual inspection, and author declarations. Some exploratory outputs are still only available through Actions artifacts; this index does not claim that all 324 historical fits are permanently archived. Future climate projections are outside the present manuscript.

## S9. Alternate-year spatial-selection sensitivity
Table S15: [eight model fits and 72 coefficients](../results/occurrence_o5_selection_verified.csv); [grid overlap and detailed diagnostics](../results/occurrence_o5_selection_verified.json), run 47464619125. All evaluation years are 2023–2025. Alternative rankings use 2021 casualty counts but are restricted to existing C5 panels; 41 additional top-200 cells remain outside the analysis. The subsets overlap, and no independent spatial validation is claimed.

## S10. Study area and cohort flow figures
Figure S1 (study area) and Figure S2 (cohort flow): run 47437403183, artifact 15894754080. Six publication files plus grid counts CSV and flow audit JSON. Main figures: run 47226119662, artifact 15790068406. Visual inspection and permanent archive pending.
