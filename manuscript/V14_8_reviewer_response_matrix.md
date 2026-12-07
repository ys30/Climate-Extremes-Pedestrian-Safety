# V14.6 Response matrix — working draft, 6 December 2026
This matrix follows the repository's original task identifiers in docs/major_revision_protocol_v13.md, not verbatim reviewer comments. It must be reconciled against the original reviewer letter before submission. All results below refer to verified runs; proposed work is explicitly marked. Numerical freeze audit 47741912734 passed 188 checks.

| Task | Status | Proposed response and evidence | Outstanding work |
|---|---|---|---|
| T1 | Partial | We corrected the exposure definition and reconstructed the five-year panel (47577750789). The collision-containing hour is partly post-event. Joint disjoint-window IRR 1.060522, and 1.077028 excluding 2022 (47607157176). | Archived prior-window value parity and harmonized retrieval comparison still need explicit verification. |
| T2 | Partial | ERA5 selected explicitly. NOAA code audit and exploratory same-stratum analysis (47689566777, 47692298167, 47694122761) identify measurement differences; condition 3 semantics unresolved. | Thresholds 0.2/0.5/1.0 mm tested successfully (47760715254); police weather/surface proxy cross-check and formal gauge validation remain. |
| T3 | Partial | Local-time matching, UTC exposures and DST handling retained. Holiday and early-2021 sensitivity (47740496126): all 27 focal dose coefficients passed within-model Holm correction. | Exact January–July analysis now completed (47760715254); school calendar and jurisdiction-specific holidays not covered. |
| T4 | Partial | Explicit occurrence-count estimand, no per-trip denominator or causal attributable burden; manuscript replacement sections V14.2. | Matched-hour descriptive summary reconciliation and any excess-count language audit. |
| T5 | Substantially addressed | Excluding 2022, containing-hour IRR 1.077028; with future binary exposure 1.063154. Spatial HAC at 50/100/200 km and calendar sensitivity support focal dose response (47702785355, 47740496126). Domain is still selected using 2022; not an independent holdout. | Harmonized specification summary and old/new exposure parity. |
| T6 | Substantially addressed | Fixed categories and piecewise log-dose models (47607761449), future-adjusted categories (47608738489), spatial HAC (47702785355). Report sparse >=5 mm/h category, and prior-window estimates without selective omission. | Integrate all continuous-dose and historical-window estimates into supplement. |
| T7 | Addressed as sensitivity | Grid/date/week sandwich and spatial Bartlett kernel results; retain covariance validity diagnostics and describe conditional score allocation limitations (47607157176, 47702785355). | No claim of exact finite-sample inference; verify all diagnostic outputs in final supplement. |
| T8 | Substantially addressed | KSI occurrence analyzed separately; no conditional severity interpretation. Leave-year-out timing models available (47607157176). | Joint KSI/non-KSI comparison and 2023 exclusion completed (47767790008); no sufficient differential evidence; category two-way covariance invalid. |
| T9 | Partial | No causal burden or extrapolation claim; document limited selected-domain generalizability. | Low-temperature exclusion completed (47760715254); coastal run failed in topology preprocessing, corrected workflow submitted. |
| T10 | Addressed with caveats | Subsequent-hour exposure added; temporal-specificity contrast for 1–2 mm/h is sensitive to covariance choice. Full-sample Holm p ranges 0.0071–0.0764 across grid/HAC methods (47702785355); not a guaranteed causal negative control. | Ensure manuscript retains non-significant alternatives and does not overstate temporal specificity. |
| T11 | Substantially addressed | Original temperature result belongs to historical baseline, not automatically transferable to corrected models. | Seasonal and annual influence completed (47774167720); 2025 IRR 1.129262, Holm p=.063059; no formal across-season joint test; some models unsupported. |
| T12 | Partial | Proposed revised title foregrounds precipitation timing and intensity. Speed-limit categories cannot establish actual speed; occurrence counts cannot establish pedestrian risk. | Verify literature and reconcile introduction and original manuscript. |
| T13 | Partial | Historical V12 replay noted in original protocol; V14 numerical consistency audit 188/188 (47741912734). | Permanent archival deposit, licenses and redistribution approval; artifacts expire. |
| T14 | Partial | Three forest plots and four CSV tables generated (47695941789). | Visual QC and updated HAC/calendar supplement figures. |
| T15 | Open | Replacement sections and frozen outputs available. | Portable complete submission candidate, references and cross-document integrity audit. |
| T16 | Author confirmation | Original protocol records sole author, University of New Mexico, USA, no funding. | Confirm name, email, affiliation wording, competing interests, ethics statement, AI-use disclosure; do not invent declarations. |

## Additional verified findings
- Calendar analysis: 9 sample settings; all 27 focal intensity estimates passed within-model Holm adjustment using grid/week covariance. With 2022, Jan–June 2021 and selected Christmas/New Year/Easter windows excluded, 57,538 collisions remained; IRRs 1.121056, 1.254187, 1.398729.
- Spatial HAC: excluding 2022, 0.5–1, 1–2, 2–5 mm/h IRRs 1.098357, 1.268414, 1.365024; all passed within-model Holm adjustment at 50/100/200 km.
- NOAA exploratory station results do not constitute formal independent validation.

## Submission gate
Do not label all sixteen tasks closed. Threshold, cold exclusion, exact January–July, temperature influence and joint outcome contrast are now completed with the stated limitations. Prioritize coastal rerun, archived exposure parity, police proxy audit, final figure QC, original reviewer-letter reconciliation and archival/author declarations. Remaining external-data and author-confirmation requirements must be explicitly resolved or disclosed. The original reviewer letter has not been retrieved in this turn.

## V14.8 integration
See [integrated manuscript sections](V14_8_integrated_revision.md). Coastal repair commit 922f48918412754db42d898abf6cedd7e3a06957 is pending validation. This matrix is not yet the verbatim response to the original reviewer letter.
