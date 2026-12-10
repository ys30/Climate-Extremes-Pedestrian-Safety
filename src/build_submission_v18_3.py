from pathlib import Path
import hashlib,json,zipfile,shutil,subprocess,re
import pandas as pd
import numpy as np
import fitz
from xml.etree import ElementTree as ET
P=Path("V18_3_submission");P.mkdir(exist_ok=True)
I=Path("v18_inputs")
E=P/"Evidence";E.mkdir(exist_ok=True)
F=P/"Figures";F.mkdir(exist_ok=True)
T=P/"Tables";T.mkdir(exist_ok=True)
checks=[]
def check(n,x):
    assert bool(x),n
    checks.append(n)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def table(d):
    return "\n".join("| "+" | ".join(map(str,row))+" |" for row in [list(d.columns),["---"]*len(d.columns)]+d.values.tolist())
def ir(r,k="IRR"):return f"{r[k]:.3f} ({r.lo:.3f}–{r.hi:.3f})"
def pv(v):return f"{v:.3g}"
def read(folder,name):return pd.read_csv(I/folder/name)
def one(d,**kw):
    for k,v in kw.items():d=d[d[k].eq(v)]
    assert len(d)==1,(kw,len(d))
    return d.iloc[0]
for folder in ["month","minute","proxy","simulation","severity","specification","figures"]:
    shutil.copytree(I/folder,E/folder,dirs_exist_ok=True)
for folder in ["month","minute","simulation","severity","specification"]:
    a=json.loads((I/folder/"manifest.json").read_text())
    b=json.loads((I/"month/manifest.json").read_text())
    if "panel_sha256" in a:check(folder+" panel hash",a["panel_sha256"]==b["panel_sha256"])
fm=json.loads((I/"figures/manifest.json").read_text())
for a in fm["files"]:check("figure source hash "+a["file"],sha(I/"figures"/a["file"])==a["sha256"])
for x in (I/"figures").iterdir():
    if x.suffix in [".png",".pdf"]:shutil.copy2(x,F/x.name)
for x in (I/"specification").glob("*.pdf"):shutil.copy2(x,F/("Specification_"+x.name))
check("eight main/supp figures",len(list(F.glob("Figure*.png")))==8)
check("nine specification figures",len(list(F.glob("Specification*.pdf")))==9)
audit=read("specification","audit.csv")
check("480 valid covariance fits",len(audit)==480 and audit.valid.all() and audit.status.eq("fitted").all())
q=read("specification","terms.csv")
rob=q.query("period=='exclude2022' and outcome=='all' and covariance=='month' and spec=='category_future' and term in ['rain_moderate','rain_strong']")
check("24 focal robustness estimates",len(rob)==24 and rob.holm_p.lt(.05).all())
m=read("month","terms.csv");s=read("month","support.csv")
c=read("severity","contrasts.csv");j=read("severity","joint.csv")
names=["dry","trace_light","light","moderate","strong","heavy"];labels=["<0.1","0.1–<0.5","0.5–<1","1–<2","2–<5","≥5"]
rows=[]
for period in ["all","exclude2022"]:
    for n,label in zip(names,labels):
        sup=one(s,period=period,subset="all",outcome="all",intensity=n)
        a=None if n=="dry" else one(m,period=period,subset="all",outcome="all",covariance="month",spec="category_future",term="rain_"+n)
        rows.append({"Sample":"All years" if period=="all" else "Excluding 2022","mm/h":label,"Matched hours":f"{sup.hours:,}","Collisions":f"{sup.events:,}","IRR (95% CI)":"1 (reference)" if a is None else ir(a),"Holm p":"—" if a is None else pv(a.holm_p)})
tab=pd.DataFrame(rows);tab.to_csv(T/"Table_2_intensity.csv",index=False)
check("category event totals",s.query("period=='all' and subset=='all' and outcome=='all'").events.sum()==82037)
annual=pd.DataFrame({"Year":[2021,2022,2023,2024,2025],"Collisions":[14450,17011,16705,16657,17214]})
annual["Collisions"]=annual.Collisions.map(lambda x:f"{x:,}")
annual.to_csv(T/"Table_1_annual.csv",index=False)
r=rob.copy();r["IRR (95% CI)"]=[ir(a) for _,a in r.iterrows()]
r["Holm p"]=r.holm_p.map(pv)
r["Subset"]=r.subset.map({"baseline":"Baseline","exclude_common_holidays":"Common holidays excluded","exclude_Jan_Jul2021":"January–July 2021 excluded","combined_calendar":"Combined calendar restrictions","exclude2021":"2021 also excluded","temp_gt0":"Temperature above 0 °C","temp_gt2":"Temperature above 2 °C","temp_gt5":"Temperature above 5 °C","center_land":"Land-centred grids","inland10":"Inland ≥10 km","inland25":"Inland ≥25 km","land90":"Land fraction ≥90%"})
r["Intensity"]=r.term.map({"rain_moderate":"1–<2","rain_strong":"2–<5"})
check("readable sensitivity labels",r.Subset.notna().all())
r=r[["Subset","Intensity","IRR (95% CI)","Holm p"]];r.to_csv(T/"Table_S1_robustness.csv",index=False)
sev=c.query("covariance=='month' and spec=='M3_future'").copy()
sevtab=pd.DataFrame({"Sample":sev.period.map({"all":"All years","exclude2022":"Excluding 2022","exclude2023":"Excluding 2023"}),"Ratio (95% CI)":[ir(a,"ratio") for _,a in sev.iterrows()],"p":sev.p.map(pv),"90% CI":[f"{a.lo90:.3f}–{a.hi90:.3f}" for _,a in sev.iterrows()]})
sevtab.to_csv(T/"Table_S2_severity.csv",index=False)
hist=read("specification","historical_T6_verified.csv")
check("historical provenance",len(hist)==1 and np.isclose(hist.iloc[0].IRR,.954923866786792))
core=Path("manuscript/V17_7_core_revision.md").read_text()
body="# "+core.split("## Title\n",1)[1].split("## Supplement and unresolved items",1)[0].strip()
body=body.replace("Retain the frozen 200-grid domain","We retained the 200-grid domain").replace("Match within grid, local year-month, weekday and hour, excluding","Matching was performed within grid, local year-month, weekday and hour, excluding").replace("Model recorded collision counts conditional on the observed stratum total.","Recorded collision counts were modelled conditional on the observed stratum total.")
body=body.replace("## Methods","## Introduction\nHourly precipitation totals represent accumulation intervals rather than instantaneous conditions. Aligning these intervals to collision timestamps is therefore a substantive exposure-assessment decision. We examined intensity-specific associations, symmetric timing diagnostics and the sensitivity of estimates to alternative exposure definitions. The study concerns recorded pedestrian collision occurrence, not causal per-trip risk.\n\n## Methods",1)
body=body.replace("## Results","## Results\n\n**Table 1. Annual collision counts.**\n\n"+table(annual),1)
start=body.index("| Current intensity (mm/h)")
end=body.index("\n\nOnly 18 collisions",start)
body=body[:start]+"**Table 2. Intensity-specific associations and matched-sample support.**\n\n"+table(tab)+body[end:]
body=body.replace("### Timing diagnostics","### Robustness across analytical specifications\nAcross 12 sample specifications excluding 2022, containing-hour IRRs ranged from 1.262 to 1.296 for 1–<2 mm/h and from 1.357 to 1.454 for 2–<5 mm/h. All 24 coefficients survived their respective within-model Holm adjustments using whole-stratum year-month covariance. These sensitivity estimates share underlying observations and are not independent replications. In the inland ≥25 km subset, IRRs were 1.262 (1.140–1.397) and 1.361 (1.145–1.618), respectively. Common holiday and temperature restrictions are proxies, not geographically resolved school calendars or direct precipitation-phase classification.\n\n### Severity-group comparisons\nThe full-sample KSI/non-KSI binary IRR ratio was 1.012 (0.940–1.090; p=0.746). The five-category joint month-cluster test yielded p=0.490. Intensity-specific contrasts remain imprecise; equivalence is not established.\n\n### Timing diagnostics")
body=body.replace("## Discussion","## Discussion",1)
body+="\n\nIndependent UK gauge validation remains outstanding. The earlier NOAA comparison is exploratory because precipitation accumulation encoding was unresolved. This limits inference about meteorological measurement error.\n\n## Conclusions\nThe evidence supports intensity-dependent recorded collision associations at 1–5 mm/h and sensitivity to exposure definitions, but does not establish causal temporal directionality or per-trip risk.\n"
captions=[("1","windows","Hourly accumulation windows; illustrative collision minute, UTC hour boundaries."),("2","intensity","All non-reference intensity categories; whole-stratum month covariance, pointwise 95% intervals."),("3","robustness","Geographic sensitivity excluding 2022, month covariance."),("4","severity","KSI/non-KSI intensity-specific ratios, month covariance."),("5","police_proxy","Collision-only police weather and surface proxy proportions among valid records."),("6","simulation","Conditional expected-count experiments under assumed RR 1.3 and trace RR 1; not observed associations.")]
body+="\n## Figures\n\n"
for n,key,caption in captions:body+=f"![Figure {n}. {caption}](Figures/Figure_{n}_{key}.png)\n\n"
body+="Filled forest markers indicate Holm-adjusted p < 0.05 within the stated family; open markers otherwise.\n"
body+="\n## Declarations\nAuthor name, correspondence, ethics determination, conflicts, funding and AI-use disclosure require author verification. Permanent data/code archive and redistribution permissions remain pending.\n"
# Preserve old references as an audit source, not an implicitly verified final bibliography.
oldzip=I/"old"/"Weather_Pedestrian_II_V16.0_candidate.zip"
with zipfile.ZipFile(oldzip) as z:
    check("old archive CRC",z.testzip() is None)
    md=[n for n in z.namelist() if n.endswith("/Manuscript.md")]
    check("old manuscript unique",len(md)==1)
    old=z.read(md[0]).decode()
    candidates=[n for n in z.namelist() if n.endswith("/Supplementary_Materials.md")]
    if len(candidates)==1:(E/"Historical_supplement_reference.md").write_text(z.read(candidates[0]).decode())
refs=re.split(r"(?im)^#{1,4} (?:\d+\. )?References\s*$",old)
if len(refs)>1:
    (E/"Prior_bibliography_for_audit.md").write_text(refs[-1].replace("&amp;","&"))
else:
    (E/"Prior_bibliography_audit_pending.txt").write_text("References heading not located; recover from V16 candidate manually.")
from reconcile_citations_v18_1 import reconcile
body=reconcile(body,I/"bibliography",E/"citation_audit",check)
(P/"Manuscript.md").write_text(body)
supp="# Supplementary materials\n\n## Sensitivity estimates\n\n"+table(r)+"\n\n## Severity contrasts\n\n"+table(sevtab)
supp+="\n\nThe reciprocal 10% ratio margin is exploratory, not scientifically validated. No general equivalence claim is made.\n\n## Historical result\nThe preceding-hour historical model yielded 3–6 h log-dose IRR 0.955 (0.930–0.981), all-coefficient Holm p=0.006754; source run 47141517086, own verified O5 results. This is specification-specific, not causal protection.\n\n## Study domain and cohort\n\n![Figure S1. Selected grid centres.](Figures/Figure_S1_grid_centres.png)\n\n![Figure S2. Frozen cohort and parallel sensitivity branch.](Figures/Figure_S2_cohort.png)\n\nFull specification curves and machine-readable coefficients, covariance audits, support, minute models, police proxies and simulation results are included in Figures and Evidence. Historical supplementary results are retained in Evidence with their original covariance labels; the independent gauge comparison is not completed.\n"
(P/"Supplementary_Materials.md").write_text(supp)
response=Path("manuscript/V17_8_point_by_point_response.md").read_text()
response=response.replace("The harmonized year-month reanalysis is in progress.","The harmonized year-month reanalysis is complete (run 48379521793).").replace("It is not yet verified.","All 240 fits and 480 covariance estimates passed the implemented checks (run 48379521793).").replace("the extended harmonized run is in progress. Final support table and valid inland estimates must be incorporated before submission.","the extended harmonized run succeeded. Table 2 now includes support and the robustness section reports the inland estimates.").replace("Current figures have not yet undergone final rendering or visual QC.","Eight revised figures were generated successfully (run 48386146761); visual QC remains pending.")
response+="\n\n## Candidate integration update\nAll 24 focal exclusion-2022 sensitivity estimates passed within-model Holm adjustment; the 12 severity base fits and joint inference are complete. The independent UK gauge request remains unresolved. Final page/line mapping and remaining claim-level verification remain pending. References have been reconstructed from the historical audit and renumbered; unused old reference 24 is omitted.\n"
(P/"Response_to_Reviewers.md").write_text(response)
(P/"Cover_Letter.md").write_text("# Cover letter — author-review draft\n\nDear Editor,\n\nWe present a revised analysis of hourly precipitation alignment and intensity-specific associations with pedestrian collisions in Great Britain. The revised work includes complete intensity reporting, whole-stratum month inference, symmetric temporal diagnostics, police proxy comparisons and methodological experiments.\n\nThe independent UK gauge validation remains outstanding. Please confirm target journal, author identity, overlapping historical manuscript status, originality, exclusive submission and all declarations before sending.\n")
(P/"README.txt").write_text("V18.1 author-review candidate only. Not submission-ready: independent UK gauge validation, remaining claim-level citation verification, complete early specification inventory, visual review, author declarations, final response locations, archive/permissions. Historical manuscript excluded from new package by provisional editorial decision; prior Git history retained. No raw linked events included.\n")
from integrate_ea_v18_3 import integrate
integrate(P,I,check)
for stem in ["Manuscript","Supplementary_Materials","Response_to_Reviewers","Cover_Letter"]:
    subprocess.run(["pandoc",stem+".md","-o",stem+".docx"],cwd=P,check=True)
    with zipfile.ZipFile(P/(stem+".docx")) as z:
        check(stem+" Word CRC",z.testzip() is None)
        root=ET.fromstring(z.read("word/document.xml"));ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        if stem=="Manuscript":check("seven embedded main figures",len(root.findall(".//w:drawing",ns))==7)
    subprocess.run(["libreoffice","-env:UserInstallation=file:///tmp/v18-lo","--headless","--convert-to","pdf","--outdir",str(P.resolve()),str((P/(stem+".docx")).resolve())],check=True)
    with fitz.open(P/(stem+".pdf")) as doc:
        check(stem+" PDF nonempty",len(doc)>0)
        for i,page in enumerate(doc):
            check(stem+" nonblank "+str(i+1),bool(page.get_text().strip()) or bool(page.get_image_info()))
            if stem=="Manuscript":
                out=Path("v18_3_previews");out.mkdir(exist_ok=True)
                page.get_pixmap(matrix=fitz.Matrix(1.1,1.1),alpha=False).save(out/f"page_{i+1:02d}.png")
(P/"quality_audit.json").write_text(json.dumps({"passed":len(checks),"checks":checks,"submission_ready":False},indent=2))
(P/"SHA256_manifest.json").write_text(json.dumps({str(x.relative_to(P)):sha(x) for x in sorted(P.rglob("*")) if x.is_file() and x.name!="SHA256_manifest.json"},indent=2))
with zipfile.ZipFile("Weather_Pedestrian_II_V18.3_candidate.zip","w",zipfile.ZIP_DEFLATED) as z:
    for x in sorted(P.rglob("*")):
        if x.is_file():z.write(x,x.relative_to(P.parent))
print("V18 candidate checks",len(checks))
