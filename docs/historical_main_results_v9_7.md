# Historical analysis: candidate main results (V9.7)

## Scope
Great Britain, 2021–2025; 200 ERA5 grids selected by 2022 casualty counts; fixed 1991–2020 local climatology. These are observational, exploratory analyses, not preregistered confirmatory tests. The spatial domain is not nationally representative.

## Candidate principal results
| Exposure | All collisions IRR (n=82,037) | KSI collisions IRR (n=25,529) | Conditional casualty KSI OR (n=80,755) |
|---|---|---|---|
| Wet 0–1 h | 1.074 (1.038–1.111) | 1.059 (1.009–1.111) | 0.938 (0.891–0.988) |
| Wet 1–3 h | 0.989 (0.962–1.017) | 0.988 (0.939–1.039) | 1.000 (0.938–1.066) |
| Wet 3–6 h | 0.977 (0.956–0.998) | 0.949 (0.909–0.991) | 0.960 (0.918–1.005) |
| Wet 6–24 h | 0.986 (0.970–1.002) | 1.010 (0.979–1.043) | 1.023 (0.988–1.059) |

Intervals are pointwise 95% CIs. Only the immediate rainfall coefficient in the all-collision model passes Holm adjustment across nine weather terms (p=0.000514). Source: `results/c5_three_outcomes_main_verified.csv` (27 rows). These models share a weather exposure definition and calendar period, but differ in unit, sample and conditioning variables; IRRs and ORs must not be multiplied or directly treated as comparable effects.

## Robustness
- Immediate rainfall all-collision association: IRR 1.065 (1.023–1.110), Holm p=0.02377, excluding 2022; 2024–2025 IRR 1.080 (1.037–1.124), Holm p=0.00189. This is temporal replication in the same selected grid domain, not an independent spatial validation.
- Five-year all-collision immediate rainfall remains significant under grid-cluster and 50/100/200 km spatial HAC (Holm p=0.000514/0.001709/0.004448/0.001962). Four-year external replication passes at 0/50 km, not 100/200 km.
- Five-year heterogeneity: absolute temperature, hot, cold, continuous wind and extreme wind significant for all collisions; temperature and continuous wind for KSI collisions. No rainfall heterogeneity test passes Holm. Lack of rejection is not equivalence.
- Cross-pipeline alignment run 47179763343: 85,336 common casualty records, 82,037 collisions, six weather quantities agree within 1e-6 in all 512,016 comparisons. Wet classification disagreements: zero. This does not independently validate ERA5 itself or control-hour weather.

## Remaining checks before freeze
1. Investigate 2024 wind/temperature heterogeneity using case versus control exposure distributions and influence diagnostics.
2. Review reporting changes and spatial selection; retain recorded and adjusted severity sensitivity.
3. Distinguish collision frequency from walking-trip risk; walking exposure is unavailable.
4. Audit manuscript methods and exact citations; do not claim causal mechanisms or future projections.

Source runs: 47141517086 (occurrence), 47156568119 (severity), 47176897515 (spatial and annual), 47179763343 (alignment).
