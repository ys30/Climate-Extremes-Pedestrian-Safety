# Response to the Editor and Reviewers — second round
Working response; do not submit until pending items, manuscript locations and author declarations are resolved. Reviewer comments below are concise English summaries of the author-provided Chinese report dated 8 December 2026. They are not verbatim English quotations. Locations refer to the current replacement core and proposed final supplementary sections, not yet final page/line numbers.

## Response to the Editor
We thank the editor and reviewers for the detailed second-round assessment. We have substantially revised the analysis and interpretation. The principal inference now uses whole-stratum calendar year-month clustering. We restored all precipitation categories, replaced the headline binary estimate with the future-adjusted intensity model, added direct symmetric timing contrasts, recovered collision minutes, examined time heaping, fitted minute-matched interpolated exposure models, evaluated police weather and surface proxies, and quantified exposure-definition sensitivity in conditional expected-count experiments. The strongest supported result is the positive association at 1–5 mm/h, not causal temporal directionality. We have removed the exploratory NOAA analysis from the replacement abstract. Independent UK gauge validation remains outstanding; the historical manuscript disposition and final declarations require author confirmation. The response below distinguishes completed changes from work still required.

## Reviewer 1 — Exposure assessment and design

### R1.1a Direct preceding versus subsequent hour contrast
**Concern:** The containing-versus-subsequent comparison conflates distance from collision and direction of time.
**Response:** We agree that the former comparison cannot isolate directionality. We now estimate preceding/subsequent, containing/subsequent and containing/preceding contrasts using their joint covariance. The preceding/subsequent ratio is 1.002 (95% CI 0.961–1.046) overall and 0.993 (0.949–1.038) excluding 2022; none of the three contrasts per sample survives Holm adjustment. The preceding and subsequent hour midpoints are symmetric around the containing-hour midpoint, not necessarily equidistant from the actual collision minute. We have withdrawn claims of limited temporal specificity.
**Location:** Methods, Exposure windows and Inference; Results, Timing diagnostics; Discussion. Evidence: run 48353419965.
**Status:** analysis and replacement text completed.

### R1.1b Within-hour split
**Concern:** Compare collisions in the first and second 30 minutes of the hour.
**Response:** We recovered the recorded minute for all 82,037 frozen collisions, with identical source-file hashes and exact hourly collision/KSI count parity. We reconditioned the matching strata by half-hour position and fitted separate and joint interaction models. Excluding 2022, the first- and second-half containing-hour IRRs were 1.095 and 1.032; the direct second/first ratio was 0.942 (0.880–1.009). After also removing heaped minutes, the ratio was 0.987 (0.913–1.068). These findings do not establish differential associations.
**Location:** Methods, Minute sensitivity; Results, Timing diagnostics. Evidence: runs 48367825754 and 48369417282.
**Status:** completed.

### R1.1c Interpolated preceding 60 minutes
**Concern:** Approximate antecedent precipitation using collision-minute weights.
**Response:** We implemented the suggested weighted interpolation and a symmetric subsequent-60-minute comparator. Comparison hours use the same exact minute as cases. The full-sample direct preceding/subsequent log-exposure coefficient ratio was 0.936 (0.771–1.136); excluding 2022 it was 0.883 (0.724–1.077). Neither is statistically distinguishable from unity. Interpolation assumes uniform rainfall within each hourly accumulation; it does not recover observed sub-hourly precipitation or establish a strictly antecedent measured exposure. Historical controls remain hour anchored.
**Location:** Methods, Minute sensitivity; Results, Timing diagnostics. Evidence: run 48369417282.
**Status:** completed.

### R1.1d Time heaping
**Concern:** Investigate clustering at minute 00 and 30.
**Response:** We found 9,092 on-hour and 8,335 half-hour records, 21.24% combined. We repeated minute analyses after excluding both positions and retained 64,610 collisions overall (51,222 excluding 2022). The corresponding preceding/subsequent ratio excluding 2022 was 0.898 (0.723–1.114). The heaping sensitivity does not recover unknown true collision times.
**Location:** Methods and Results, minute sections. Evidence: runs 48367825754 and 48369417282.
**Status:** completed.

### R1.2 Independent rainfall validation and police proxies
**Concern:** Replace the unresolved NOAA comparison with appropriate UK hourly rainfall or radar, and evaluate police weather and surface records.
**Response:** We agree that the NOAA encoding issue prevents treating those data as a definitive validation. NOAA results have been removed from the replacement abstract and are designated exploratory supplementary evidence. We completed collision-only proxy analyses using 75,681 valid fine/rain records and 79,429 dry/wet surface records. Police rain proportions were 27.1% for ERA5 0.1–<0.5 mm/h and 66.1% for 1–<2 mm/h. Kappa across thresholds 0.1, 0.2, 0.5 and 1.0 mm was 0.396, 0.454, 0.402 and 0.262. These comparisons are not independent gauge validation or error-rate estimates for comparison hours. The NOAA wet-frequency discrepancy alone does not establish ERA5 bias. A UK MIDAS/EA/SEPA gauge validation protocol has been recorded, but actual UK gauge acquisition and same-sample replacement regression have not been completed.
**Location:** Abstract, Methods and Results, Police proxy; Discussion; proposed station supplement. Evidence: run 48372940218; V17_4_UK_gauge_validation_protocol.md.
**Status:** partial; independent observation analysis remains a substantive open item.

### R1 minor 1 Window schematic and timestamp semantics
**Concern:** Show all accumulation windows, collision time and timestamp interpretation.
**Response:** Methods now defines the preceding, containing, subsequent and disjoint historical intervals relative to UTC hour h. An hourly precipitation timestamp represents the preceding completed accumulation in the retrieval convention. The historical 1–3, 3–6 and 6–24 h intervals remain anchored to h; they were not shifted to the exact collision minute. We will not claim a fully shifted historical comparison. A publication-quality schematic remains to be generated and checked against the documented API convention.
**Location:** Methods, Exposure windows; proposed Figure 1.
**Status:** text completed; figure and final source verification pending.

### R1 minor 2 School holidays
**Concern:** Account for differing school calendars across Great Britain.
**Response:** Common Christmas/New Year/Easter windows and January–July 2021 exclusions were used in earlier sensitivity analyses. The harmonized year-month reanalysis is in progress. These are not country-specific school holidays or local restrictions. We acknowledge that geographically resolved school-term data have not been incorporated.
**Location:** proposed calendar sensitivity supplement and limitations.
**Status:** partial.

### R1 minor 3 Rain versus snow
**Concern:** Distinguish precipitation phase beyond hourly temperature cutoffs.
**Response:** The 0, 2 and 5 degree Celsius exclusions are temperature proxies and do not directly classify snow, rain or road ice. The revised sensitivity grid includes these masks. No ERA5 snowfall or wet-bulb phase classification has yet been fitted. This limitation will remain explicit.
**Location:** proposed temperature sensitivity supplement and limitations.
**Status:** partial.

## Reviewer 2 — Statistical rigor

### R2.1 Whole-stratum covariance
**Concern:** Use clustering that contains complete conditional strata and report invalid matrices.
**Response:** We now use exact conditional stratum scores clustered by local calendar year-month, with G/(G−1) correction and t(G−1) reference distribution. There are 60 clusters overall and 48 excluding 2022. Of 102 attempted fits in the initial revised covariance grid, four were quarantined for ill-conditioning. Among 98 remaining fits, invalid covariance counts were 0/98 for month, 0/98 for grid, 3/98 for grid/date, 9/98 for grid/week and 68/98 for grid/month. Matrix validity is not a guarantee against residual dependence across months. Annual models may have rank deficiency with only 12 clusters. We do not silently repair invalid matrices.
**Location:** Methods, Inference; proposed covariance diagnostic supplement. Evidence: run 48353419965.
**Status:** initial covariance audit complete; extended sensitivity run pending.

### R2.2 Consistent abstract model
**Concern:** The earlier abstract mixed binary and future-adjusted category models.
**Response:** We now lead with the future-adjusted category model and month covariance. Excluding 2022, IRRs are 1.268 (1.167–1.379) and 1.365 (1.182–1.576) for 1–<2 and 2–<5 mm/h. The future-adjusted binary result remains secondary: overall 1.042 (1.006–1.080), Holm p=0.257; exclusion-2022 1.063 (1.021–1.107), Holm p=0.043.
**Location:** Abstract; Results, Intensity-specific associations.
**Status:** replacement text completed.

### R2.3 All categories, support and inland estimates
**Concern:** Report trace and heavy categories, their support, and valid inland estimates.
**Response:** The replacement Results table includes all six categories. Overall trace IRR is 1.020 (0.985–1.057), and heavy IRR is 1.071 (0.539–2.126). The heavy category contains only 51 matched hours and 18 collisions. We acknowledge that earlier valid grid-clustered inland estimates must not be omitted because an alternative covariance was invalid. The initial month analysis includes inland subsets and support tables; the extended harmonized run is in progress. Final support table and valid inland estimates must be incorporated before submission.
**Location:** Results, Intensity-specific associations; proposed Table 2 and Figure 2; sensitivity supplement.
**Status:** partial; final tables and inland integration pending.

### R2 minor 1 Numerical precision
**Concern:** Use three decimals rather than six.
**Response:** Core replacement text now reports IRRs and confidence limits to three decimals, retaining sufficient precision for small p-values and unrounded machine-readable outputs. Full manuscript and supplement consistency checks remain pending.
**Location:** replacement Results tables.
**Status:** partial.

### R2 minor 2 Exploratory contrasts and specification curve
**Concern:** Acknowledge post hoc exploration and unstable current/future contrasts; provide specification curve.
**Response:** The revised text labels temporal contrasts as diagnostics, not confirmatory causal tests. We report model-specific Holm families and explicitly deny global correction across exploratory specifications. We submitted a 240-fit sensitivity grid spanning sample periods, calendar, temperature, geography, binary thresholds and intensity categories, with separate curves for nonexchangeable estimands. It is not yet verified. The O5 historical ledger has been located; a complete earlier exploration inventory is still required.
**Location:** Methods, Inference; proposed specification supplement.
**Status:** partial.

### R2 minor 3 KSI and non-KSI precision
**Concern:** Interpret absence of differences using precision or equivalence.
**Response:** We repeated the joint outcome analysis using stacked whole-stratum scores. Binary KSI/non-KSI ratios were 1.012 (0.940–1.090) overall, 1.018 (0.936–1.107) excluding 2022 and 1.007 (0.926–1.096) excluding 2023. The five-category joint month-cluster F-reference p-values were 0.490, 0.489 and 0.331. The overall binary 90% interval (0.951–1.077) lies within an exploratory reciprocal 10% ratio margin; the principal intensity categories do not meet this margin. We do not claim formal equivalence because the margin was not scientifically justified or preregistered. The overall binary 95% interval remains compatible with approximately 6.0% lower to 9.0% higher relative association.
**Location:** proposed severity supplement and Results summary; integration pending. Evidence: run 48383090859.
**Status:** analysis completed; manuscript integration pending.

### R2 minor 4 2023 influence diagnostic
**Concern:** Move adaptive grid deletion to supplement.
**Response:** We agree. This is an adaptive diagnostic, not an exclusion rule or independent validation. The revised core does not feature the diagnostic. Preserve original results in the supplement with their original covariance labels.
**Location:** proposed influence supplement.
**Status:** core scope updated; final supplement assembly pending.

## Reviewer 3 — Significance and interpretation

### R3.1 Quantify methodological contribution
**Concern:** Demonstrate how temporal displacement and weak-rain classification may attenuate associations.
**Response:** We completed conditional expected-count experiments on the frozen matched panel. With imposed RR=1.3 for >=0.5 mm and trace RR=1, correct alignment recovers 1.300; preceding and subsequent 0.5-mm exposures yield 1.188 and 1.189. The aligned 0.1-mm exposure yields 1.088, and displaced 0.1-mm exposures yield 1.080 and 1.085. Hypothetical 5% symmetric classification error yields mean IRR 1.169 across 20 perturbations. These are synthetic associations conditional on assumptions, not estimated bias in the observed study. We recommend verifying interval-ending metadata, matching comparison time consistently, reporting multiple justified thresholds and avoiding automatic causal interpretation of a containing hour. We do not recommend a universal threshold.
**Location:** Methods and Results, Expected-count experiments; Discussion. Evidence: run 48373709765.
**Status:** completed.

### R3.2 Trace precipitation and threshold interpretation
**Concern:** Discuss the near-null trace category and potential weak-rain bias.
**Response:** The replacement Discussion distinguishes intensity heterogeneity from spatial averaging, intermittency and recording practices. Police proxy proportions increase with ERA5 intensity; these findings are compatible with, but do not prove, weak-rain misclassification. Changing thresholds also changes exposed and reference populations, so a larger IRR is not proof that a threshold is more accurate. The independent gauge question remains open.
**Location:** Results, Proxy agreement; Discussion.
**Status:** interpretation completed; gauge validation outstanding.

### R3.3 Scope and historical manuscript
**Concern:** Remove tangential historical work and clarify potentially overlapping manuscript.
**Response:** The revised core focuses on precipitation alignment and intensity, with temperature, wind interaction and adaptive grid deletion retained only as supplementary exploration. We recommend excluding the historical preceding-hour manuscript from the new submission bundle while retaining the Git history and reproducibility record. Author confirmation of whether any overlapping work has been submitted, published, or is planned separately is required. Any relevant overlap must be disclosed in the cover letter; we cannot assert originality or exclusivity without confirmation.
**Location:** proposed supplement, cover letter and package manifest.
**Status:** author decision and final packaging pending.

### R3 minor 1 Collision frequency versus per-trip risk
**Concern:** Discuss potential implications of reduced pedestrian activity.
**Response:** Recorded counts combine activity and hazard. If pedestrian volume decreases during rainfall, and other relevant factors are held constant, a positive count association could understate a per-trip rate association. This is conditional reasoning; we have no measured pedestrian activity denominator and cannot infer the direction or magnitude of a per-trip causal effect.
**Location:** Discussion, proposed expanded limitations paragraph.
**Status:** draft response complete; final source-linked text pending.

### R3 minor 2 Mechanisms
**Concern:** Discuss visibility, friction and driver behaviour without causal overstatement.
**Response:** The revised Discussion identifies visibility, road friction, driver behaviour and pedestrian route/activity changes as possible mechanisms, not directly measured mediators. Specific literature citations and claims require final reference verification.
**Location:** Discussion.
**Status:** partial.

### R3 minor 3 Title
**Concern:** Replace Dose–Response with Intensity-Dependent Associations.
**Response:** We adopted “Temporal Alignment and Intensity-Dependent Associations of Precipitation with Pedestrian Collisions in Great Britain: A Five-Year Matched Analysis”.
**Location:** title and replacement abstract.
**Status:** core title updated; final package consistency pending.

## Reviewer 4 — Reproducibility, figures and writing

### R4.1 Point-by-point reply and historical T6 correction
**Concern:** Replace the summary matrix with a structured response; correct provenance of the 3–6 h estimate.
**Response:** We apologise for the incorrect attribution. The estimate comes from our own results/occurrence_o5_verified.csv, source run 47141517086, model all:all:dose, term log_r36: IRR 0.9549238668, CI 0.9296401239–0.9808952603, all-coefficient Holm p=0.0067539088 (rain-family Holm p=0.0025327158). It is a historical specification-dependent association, not a reviewer-generated result or evidence of causal protection. This response now addresses individual comments with locations and limitations.
**Location:** historical result supplement and response letter; final line numbers pending.
**Status:** provenance verified; response drafted.

### R4.2 Figure numbering and encoding
**Concern:** Correct mismatched severity/robustness filenames, log ticks, overlapping labels and inconsistent filled markers.
**Response:** We agree. Final figures will use consistent numbering, linear IRR axes with ordinary tick labels, and filled markers only for results passing the stated Holm family. Different covariance methods will be separated or explicitly labelled. Extreme categories must remain visible with their full intervals, or an explicitly marked truncation. Current figures have not yet undergone final rendering or visual QC.
**Location:** proposed Figures 2–4 and captions.
**Status:** pending.

### R4 minor 1 Revision-process language
**Concern:** Remove version references and revision-process wording.
**Response:** The replacement scientific core removes the obsolete V14.8 results cross-reference and focuses on the study rather than revision history. Internal working headings and evidence ledger will not be included in publication text. Full assembled manuscript still needs a search and cleanup.
**Location:** Introduction and Discussion.
**Status:** partial.

### R4 minor 2 Tables
**Concern:** Thousands separators and human-readable labels.
**Response:** Core tables now use human-readable sample and intensity labels; final tables will include thousands separators and explicit mm/h categories. All final table captions and cross-references remain subject to assembly checks.
**Location:** proposed Tables 1–3.
**Status:** partial.

### R4 minor 3 Map and flow diagram
**Concern:** Restore study domain map and collision-level flow.
**Response:** We agree. The map should display the selected 200-grid domain rather than imply complete national coverage. The cohort diagram must distinguish casualties from unique collisions and show verified exclusions at each stage. We will not invent unverified upstream counts. Final diagrams are pending.
**Location:** proposed Figures S1–S2.
**Status:** pending.

### R4 minor 4 References
**Concern:** Uncited reference 24, residual HTML entities, metadata for references 5, 13 and 29.
**Response:** These items remain explicit final reference-audit tasks. Reference numbering must be reconciled against the final text; reference 24 should be removed if unused or cited only for a claim it genuinely supports. Decode HTML entities and verify metadata against primary publisher/DOI records. No completed metadata verification is claimed.
**Location:** references and claim-level audit.
**Status:** pending.

### R4 minor 5 Declarations and archive
**Concern:** Complete author, correspondence, ethics, conflicts, AI-use, journal and permanent DOI information.
**Response:** These declarations require author confirmation and journal-specific requirements. A reproducibility archive and GitHub artifacts exist, but a permanent DOI deposit has not been completed. We will not fabricate author approvals, ethics determinations, declarations or a DOI. Confirm redistribution permissions and privacy before depositing event-level material.
**Location:** declarations, data/code availability and cover letter.
**Status:** pending author confirmation and deposit.

## Release gate
Before a submission-ready package is frozen: verify the harmonized sensitivity results; integrate severity results and all category support/inland estimates; resolve or explicitly disclose independent gauge validation; inventory earlier exploration; complete figures, references and final page/line locations; obtain author decisions and declarations; confirm archive permissions. This document is a working point-by-point response and is not a claim that all reviewer requests have been satisfied.
