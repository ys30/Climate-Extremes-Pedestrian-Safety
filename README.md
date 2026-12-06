# Climate Extremes and Pedestrian Safety

Phase II research on hourly weather exposure and recorded pedestrian collision occurrence in Great Britain (STATS19).

**Status: major revision in progress (V14.2).** [Working manuscript sections](manuscript/V14_2_revision_sections.md). This is an observational matched analysis, not a causal estimate of pedestrian per-trip risk.

## Study design
- 2021–2025: 82,037 recorded pedestrian collisions, including 25,529 KSI collisions, across 200 selected grid cells.
- Conditional Poisson regression in matched hourly strata.
- ERA5 hourly precipitation, explicit accumulation-window alignment, historical and subsequent-hour precipitation diagnostics, intensity-specific models.
- Domain selected using 2022 counts; excluding 2022 tests temporal robustness within the selected domain.
- Grid-clustered and grid/date or grid/week two-way covariance sensitivity estimates.

## Verified revision results
| Analysis | IRR | 95% CI | Holm p |
|---|---:|---:|---:|
| Collision-containing hour, >=0.1 mm, full sample | 1.061 | 1.029–1.093 | 0.001490 |
| Same, excluding 2022 | 1.077 | 1.038–1.118 | 0.001075 |
| Containing hour 0.5–<1 mm/h, adjusted for future intensity | 1.095 | 1.042–1.150 | 0.006651 |
| Containing hour 1–<2 mm/h, adjusted for future intensity | 1.244 | 1.159–1.336 | 0.000000128 |
| Containing hour 2–<5 mm/h, adjusted for future intensity | 1.329 | 1.206–1.466 | 0.000000616 |

Grid/week two-way covariance; correction within each model, not across all specifications. Highest intensity category (>=5 mm/h) has only 18 collisions and wide uncertainty. A containing-hour exposure includes post-collision precipitation. Subsequent-hour precipitation is a diagnostic rather than a guaranteed causal negative control.

## Reproducible results
- [Timing reconstruction](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47577750789)
- [Timing models](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47607157176)
- [Dose response](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47607761449)
- [Current versus subsequent intensity](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47608738489)
- [Exploratory NOAA flag audit](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47689566777)
- [Exploratory station regression](https://github.com/ys30/Climate-Extremes-Pedestrian-Safety/actions/runs/47694122761)
- [Revised figures workflow](.github/workflows/revision-v14-1-figures.yml)

NOAA station analyses are exploratory: all positive one-hour field records in the 2024 audit used condition 3, with unresolved accumulation semantics. Station associations are not formal external validation. The matched comparison replaces only containing-hour precipitation; other weather covariates remain ERA5.

## Remaining work
Formal independent gauge validation (MIDAS access), corrected-model spatial HAC sensitivity, calendar/pandemic sensitivity, manuscript integration and exact reviewer-response reconciliation. No submission-ready claim.

## Original project context
Phase I: https://github.com/ys30/Climate-Pedestrian-Safety-STATS19. Original Phase II scope also considered climate anomalies, urban–rural heterogeneity, longer historical extensions and future scenarios; these are not claimed as completed by the present revision.

Official collision source: https://www.gov.uk/government/statistical-data-sets/road-safety-open-data
