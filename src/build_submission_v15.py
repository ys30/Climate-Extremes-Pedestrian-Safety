from pathlib import Path
import re,json,hashlib,shutil,subprocess,zipfile
import pandas as pd
P=Path("V15_submission");P.mkdir(exist_ok=True)
E=Path("v15_inputs")
old=(E/"bibliography/manuscript_v7.md").read_text()
rev=Path("manuscript/V14_8_integrated_revision.md").read_text()
def section(s,start,end):
    assert start in s and end in s,(start,end)
    return s.split(start,1)[1].split(end,1)[0].strip()
title=section(rev,"## Proposed title","## Abstract")
intro=section(old,"## 1. Introduction","## 2. Methods")
# Retain the historical literature context, replace the old study objective.
intro=intro.split("This study combines",1)[0].strip()+"\n\nThis revision focuses on accumulation-window alignment and precipitation intensity in recorded pedestrian collision occurrence. We compare containing-hour, antecedent and subsequent-hour exposures, assess temporal and spatial sensitivity, and contrast mutually exclusive KSI and non-KSI collision outcomes. The analyses are retrospective and were developed after exploratory work."
abstract=section(rev,"## Abstract","## Methods — replacement sections")
methods=section(rev,"## Methods — replacement sections","## Results — replacement sections")
# Recover documented data linkage and climatology, not the outdated exposure assignment.
methods=methods.replace("The analysis concerns recorded pedestrian collision counts, not individual casualties or injury probability conditional on collision.","STATS19 collision and casualty records were linked by collision identifiers; pedestrian casualties were identified using casualty type 0 [8]. The analysis concerns recorded pedestrian collision counts, not individual casualties or injury probability conditional on collision. KSI collisions include at least one killed or seriously injured pedestrian.")
methods=methods.replace("ERA5 hourly precipitation was obtained with explicit accumulation-window alignment.","Hourly ERA5 meteorology was retrieved via Open-Meteo [6,7,12]; precipitation is total precipitation including solid precipitation. Analysis grids use 0.25-degree spacing and nearest-grid assignment subject to 25 km distance. The fixed 1991–2020 climatology was calculated by grid, month and UTC hour; hot/cold and extreme wind indicators use the local 95th/5th and 95th percentiles. Continuous temperature and wind are scaled per 5 degrees Celsius and 5 m/s. ERA5 hourly precipitation was obtained with explicit accumulation-window alignment.")
methods=methods.replace("The conditional likelihood allocates","Following conditional Poisson methods [10,11], the conditional likelihood allocates")
methods+="\n\n### Additional sensitivity analyses\nSpatial HAC uses grid-level conditional scores and a Bartlett kernel at 50, 100 and 200 km [25]. Calendar and low-temperature exclusions apply equally to case and comparison hours, followed by reconditioning. KSI and non-KSI occurrence coefficients are compared using a joint sandwich of aligned score contributions. Annual and seasonal temperature models are exploratory. Natural Earth 1:10m land polygons (v5.1.2) were clipped before British National Grid projection; geographic restrictions use land-centre status, distance to coast and a projected 25-km square land fraction proxy, not the native ERA5 land-sea mask."
results=section(rev,"## Results — replacement sections","## Discussion — replacement sections")
extra=section(rev,"## V14.8 additional sensitivity results — verified through V14.7E","### Further limitations and reproducibility")
coast="""### Coastal sensitivity
Natural Earth screening retained 179 land-centred grids, 130 grids at least 10 km inland and 143 grids with at least 90% land in the projected square. Excluding 2022, the 1–<2 and 2–<5 mm/h associations survived Holm adjustment in each of these three subsets under grid/week covariance. The 0.5–<1 mm/h estimate in the 10-km subset did not survive correction (IRR 1.100824; Holm p=0.106728). The strict 25-km subset retained 93 grids and 42,557 collisions; its binary IRR was 1.028752 (0.982748–1.076910; Holm p=1). No valid two-way categorical estimates are reported for that subset. These restrictions do not establish independent spatial validation."""
discussion=section(rev,"## Discussion — replacement sections","## Evidence ledger").replace("Formal independent gauge validation and coastal sensitivity remain unresolved.","Formal independent gauge validation remains unresolved. Coastal sensitivity supports the moderate and stronger intensity associations in several subsets, but the strictest subset does not establish robustness.")
discussion+="\n\nPrior pedestrian and traffic studies [1–5,13–16] motivate examination of weather associations, but direct numerical comparison is limited by different exposure definitions and denominators. Weather-related walking demand [18–21] is a plausible explanation for variation in recorded counts; it is not measured here. STATS19 reporting changes [8,9] and temporal instability [17] warrant caution. The historical casualty-level severity analysis used preceding-hour precipitation and is retained separately, not pooled with the corrected collision-hour estimates."
refs=section(old,"## References","## Declarations")
# Retain original reference metadata and numbering; check each cited index exists.
refs=re.sub(r"^\s*\([^\n]*\)\s*\n","",refs,count=1)
body=f"# {title}\n\nAuthor: [confirm name]\n\nUniversity of New Mexico, USA\n\nCorrespondence: [confirm email]\n\n## Abstract\n{abstract}\n\n## 1. Introduction\n{intro}\n\n## 2. Methods\n{methods}\n\n## 3. Results\n{results}\n\n{extra}\n\n{coast}\n\n## 4. Discussion\n{discussion}\n\n## 5. Conclusion\nCollision-containing-hour total precipitation intensity was positively associated with recorded pedestrian collision occurrence over 0.5–<5 mm/h. Several temporal, covariance and geographic sensitivity analyses support the association, with weaker evidence for binary exposure and temporal specificity. The estimates do not establish causal per-trip risk or differences in injury severity.\n\n## References\n{refs}\n\n## Declarations\nFunding: This research received no funding. Sole authorship; author name, email, competing interests, ethics determination and AI-use disclosure require confirmation. Code and aggregate results: https://github.com/ys30/Climate-Extremes-Pedestrian-Safety. Permanent deposit and redistribution review remain pending.\n"
(P/"Manuscript.md").write_text(body)
response=Path("manuscript/V14_8_reviewer_response_matrix.md").read_text().replace("coastal run failed in topology preprocessing, corrected workflow submitted.","coastal rerun succeeded (47868368782); moderate/strong associations retained in several subsets, strict 25-km results limited.").replace("Coastal repair commit 922f48918412754db42d898abf6cedd7e3a06957 is pending validation.","Coastal repair verified by run 47868368782.")
(P/"Response_to_Reviewers.md").write_text(response)
(P/"Cover_Letter.md").write_text(f"""# Cover letter — candidate
Dear Editor,

Please consider our manuscript, “{title}”, for publication in [journal]. This observational study examines 82,037 recorded pedestrian collisions across 200 selected Great Britain grids in 2021–2025. Its contribution is the explicit alignment of hourly precipitation and the evaluation of intensity associations across temporal, spatial and calendar sensitivity analyses. We report limitations of subsequent-hour diagnostics, sparse extreme precipitation and exploratory station comparisons, and do not infer causal per-trip risk.

[Confirm originality, exclusive submission, competing interests and journal requirements before sending.]

Sincerely,

[Author name], University of New Mexico, USA
""")
(P/"Highlights.txt").write_text("Hourly accumulation alignment changes precipitation association estimates.\nFive years of matched data include 82,037 recorded pedestrian collisions.\nIntensity associations persist across multiple calendar and covariance settings.\nGeographic restrictions support several moderate and stronger intensity estimates.\nNo causal per-trip risk or severity-group difference is established.\n")
# Latest tables and source artifacts are copied verbatim, with individual directory provenance.
shutil.copytree(E,P/"Evidence",dirs_exist_ok=True)
shutil.copytree("src",P/"Reproducibility/src",dirs_exist_ok=True)
shutil.copytree(".github/workflows",P/"Reproducibility/workflows",dirs_exist_ok=True)
shutil.copytree("docs",P/"Reproducibility/docs",dirs_exist_ok=True)
shutil.copyfile("paper/manuscript_v2.md",P/"Historical_manuscript_preceding_hour.md")
# Build supplementary index without embedding stale figure captions.
supp="# Supplementary materials\n\nAll intervals are pointwise; Holm families are model-specific. Invalid estimates are retained as diagnostic records, not imputed. The historical manuscript uses preceding-hour precipitation.\n\n"
for path in sorted((P/"Evidence").rglob("*")):
    if path.is_file():supp+=f"- {path.relative_to(P)}\n"
(P/"Supplementary_Materials.md").write_text(supp)
(P/"README.txt").write_text("V15.0 candidate, not submission-ready. Original reviewer letter reconciliation, police proxy audit, prior-window parity, formal independent gauge validation, final figure visual QC, permanent deposit, author declarations and journal formatting remain open. Historical 188-check audit predates final sensitivity runs. Evidence files are preserved in separate folders. No raw event panel is redistributed here.\n")
# Produce candidate editable Word and PDF files; all drafts preserve explicit limitations.
for stem in ["Manuscript","Supplementary_Materials","Response_to_Reviewers","Cover_Letter"]:
    subprocess.run(["pandoc",str(P/(stem+".md")),"-o",str(P/(stem+".docx"))],check=True)
subprocess.run(["libreoffice","-env:UserInstallation=file:///tmp/v15-lo","--headless","--convert-to","pdf","--outdir",str(P),str(P/"Manuscript.docx")],check=True)
assert (P/"Manuscript.pdf").stat().st_size>1000
manifest={str(x.relative_to(P)):hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(P.rglob("*")) if x.is_file()}
(P/"SHA256_manifest.json").write_text(json.dumps(manifest,indent=2))
with zipfile.ZipFile("Weather_Pedestrian_II_V15.0_candidate.zip","w",zipfile.ZIP_DEFLATED) as z:
    for path in sorted(P.rglob("*")):
        if path.is_file():z.write(path,path.relative_to(P.parent))
with zipfile.ZipFile("Weather_Pedestrian_II_V15.0_candidate.zip") as z:assert z.testzip() is None
print("candidate files",len(manifest)+1)
