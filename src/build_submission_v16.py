from pathlib import Path
import json,hashlib,zipfile,shutil,subprocess,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from xml.etree import ElementTree as ET
import fitz
with zipfile.ZipFile("Weather_Pedestrian_II_V15.2_candidate.zip") as z:
    assert z.testzip() is None
    assert all(not Path(n).is_absolute() and ".." not in Path(n).parts for n in z.namelist())
    z.extractall("v16_work")
P=Path("v16_work/V15_submission")
assert P.is_dir()
checks=[]
def check(name,condition):
    assert bool(condition),name
    checks.append(name)
old=json.loads((P/"SHA256_manifest.json").read_text())
for k,v in old.items():check("input hash "+k,hashlib.sha256((P/k).read_bytes()).hexdigest()==v)
for folder in ["descriptives","wind_influence","publication_audit"]:
    shutil.copytree(Path("v16_inputs")/folder,P/"Evidence"/folder,dirs_exist_ok=True)
E=P/"Evidence"
def read(n,folder):
    return pd.read_csv(E/folder/n)
def one(d,**kw):
    for k,v in kw.items():d=d[d[k].eq(v)]
    assert len(d)==1,(kw,len(d))
    return d.iloc[0]
def table(d):
    return "\n".join("| "+" | ".join(map(str,row))+" |" for row in [list(d.columns),["---"]*len(d.columns)]+d.values.tolist())
def ir(r):return f"{r.IRR:.3f} ({r.lo:.3f}–{r.hi:.3f})"
def pval(v):return f"{v:.3g}"
def near(a,b):return np.isclose(a,b,rtol=2e-6,atol=2e-6)
def finite_intervals(d):
    q=d.dropna(subset=["IRR"])
    return ((q.lo>0)&(q.lo<=q.IRR)&(q.IRR<=q.hi)).all()
x=read("exposure.csv","descriptives")
w=read("weather.csv","descriptives")
c=read("correlation.csv","descriptives")
g=read("coastal.csv","descriptives")
d=read("dose_contrasts.csv","descriptives")
i=read("interaction_terms.csv","wind_influence")
j=read("influence_refits.csv","wind_influence")
m=json.loads((E/"descriptives/manifest.json").read_text())
n=json.loads((E/"wind_influence/manifest.json").read_text())
check("panel provenance",m["panel_sha256"]==n["panel_sha256"])
check("frozen counts",m["hours"]==303909 and m["events"]==82037 and m["ksi_events"]==25529)
check("42 exposure rows",len(x)==42)
check("630 correlation rows",len(c)==630)
check("correlation bounds",c.r.between(-1,1).all())
check("wet hour counts",(x.wet_hours<=x.hours).all() and np.allclose(x.wet_hours/x.hours,x.wet_hour_fraction))
check("wet event counts",(x.wet_events<=x.events).all() and np.allclose(x.wet_events/x.events,x.wet_event_fraction))
check("annual hour partitions",x[x.period.isin(["2021","2022","2023","2024","2025"])].groupby("window").hours.sum().eq(303909).all())
check("annual event partitions",x[x.period.isin(["2021","2022","2023","2024","2025"])].groupby("window").events.sum().eq(82037).all())
check("wet collision total",one(x,period="all",window="same").wet_events==19409)
check("wet hour total",one(x,period="all",window="same").wet_hours==69908)
check("coastal count",one(g,period="all",subset="square_land_below_50pct").subset_events==3808)
for label,z in [("dose",d),("interaction",i),("deletion",j)]:check(label+" interval integrity",finite_intervals(z))
for period,expected in [("all",1.092799),("exclude2022",1.078997)]:
    a=one(i,period=period,outcome="all",spec="interaction",covariance="week",term="wind_x_wet")
    check("interaction "+period,near(a.IRR,expected))
for deleted,expected in [(0,1.051319),(1,1.062749),(5,1.046560),(10,1.030304)]:
    a=one(j,outcome="all",deleted=deleted,covariance="week",term="wet_same")
    check("2023 deletion "+str(deleted),near(a.IRR,expected) and a.holm_p>.05)
for dose,expected in [(.5,1.106077),(2.,1.314126),(5.,1.561309)]:
    a=one(d,period="exclude2022",outcome="all",covariance="week",window="same",dose_mm=dose)
    check("continuous contrast "+str(dose),near(a.IRR,expected))
    check("dose support "+str(dose),bool(a.within_positive_p99)==(dose<=2.7))
# Main text additions preserve existing figures and tables.
body=(P/"Manuscript.md").read_text()
add=Path("manuscript/V15_6_additional_results.md").read_text()
def section(s,start,end):
    return s.split(start,1)[1].split(end,1)[0].strip()
desc=section(add,"## Exposure distributions","## Continuous precipitation contrasts")
dose=section(add,"## Continuous precipitation contrasts","## Coastal exposure support")
# Historical estimate is review-reported and not independently rechecked; omit from main result.
dose=re.sub(r"The historical preceding-hour model reported.*?corrected-model result\. ","",dose)
coastal=section(add,"## Coastal exposure support","## Wind interaction and 2023 influence")
wind=section(add,"## Wind interaction and 2023 influence","## Evidence")
labels={"same":"Containing hour","prior":"Preceding hour","r13":"Antecedent 1–3 h","r36":"Antecedent 3–6 h","r624":"Antecedent 6–24 h","future":"Subsequent hour"}
z=x[x.period.eq("all")]
main=pd.DataFrame({"Window":z.window.map(labels),"Wet grid-hours":z.wet_hours.map(lambda v:f"{v:,}"),"Wet hours (%)":z.wet_hour_fraction.map(lambda v:f"{100*v:.2f}"),"Collisions in wet hours":z.wet_events.map(lambda v:f"{v:,}"),"Collisions (%)":z.wet_event_fraction.map(lambda v:f"{100*v:.2f}")})
main.to_csv(P/"Tables/Table_4.csv",index=False)
insert="### Exposure distributions and additional diagnostics\n"+desc+"\n\nTable 4 describes the distribution of wet exposure.\n\n**Table 4. Matched-sample wet exposure (at least 0.1 mm per window).**\n\n"+table(main)+"\n\n"+coastal+"\n\n### Continuous-dose and exploratory diagnostics\n"+dose+"\n\n"+wind
check("discussion anchor",body.count("## 4. Discussion")==1)
body=body.replace("## 4. Discussion",insert+"\n\n## 4. Discussion")
body=body.replace("## 3. Results","### Additional descriptive and exploratory analyses\nExposure proportions were calculated over event-containing matched grid-hours, with collision-weighted proportions separately reported. Continuous contrasts transform the fitted log(1+precipitation) coefficients and pointwise intervals. The exploratory wind interaction and data-adaptive 2023 grid-deletion diagnostics use the corrected binary model including subsequent-hour precipitation; Holm correction is within each model.\n\n## 3. Results",1)
# Use a linear axis for timing plot, as requested; never truncate intervals.
timing=list(E.rglob("revision_timing_models.csv"));check("timing source",len(timing)>=1)
q=pd.read_csv(timing[0]);q=q[q.model.isin(["all:all:M2_disjoint","exclude2022:all:M2_disjoint"])&q.covariance.eq("week")&q.term.str.startswith("wet_")]
check("timing plot rows",len(q)==10)
fig,ax=plt.subplots(figsize=(7.2,5.2))
y=np.arange(len(q))[::-1]
ax.errorbar(q.IRR,y,xerr=[q.IRR-q.lo,q.hi-q.IRR],fmt="none",ecolor="#235778",capsize=3)
for yy,(_,r) in zip(y,q.iterrows()):
    ax.plot(r.IRR,yy,"o",markeredgecolor="#235778",markerfacecolor="#235778" if r.holm_p<.05 else "white")
ax.axvline(1,color=".45",ls="--")
ax.set_yticks(y,[("All years" if m.startswith("all:") else "Exclude 2022")+" / "+labels[k.removeprefix("wet_")] for m,k in zip(q.model,q.term)],fontsize=9)
lo=min(.85,q.lo.min()-.015);hi=max(1.2,q.hi.max()+.015)
ax.set_xlim(lo,hi);ax.set_xlabel("Incidence rate ratio (95% CI)")
fig.tight_layout()
for ext in ["png","pdf"]:fig.savefig(P/"Figures"/("Figure_1_timing."+ext),dpi=300,bbox_inches="tight")
plt.close(fig)
body=body.replace("Disjoint precipitation windows under grid/week covariance.","Disjoint precipitation windows under grid/week covariance. Linear axis; filled points indicate within-model Holm p < 0.05.")
(P/"Manuscript.md").write_text(body)
supp=(P/"Supplementary_Materials.md").read_text()
supp+="\n\n## Additional exposure and influence tables\n\n"
a=w[w.period.eq("all")];supp+=table(pd.DataFrame({"Variable":a.variable,"Mean":a["mean"].map(lambda v:f"{v:.4f}"),"SD":a.sd.map(lambda v:f"{v:.4f}"),"5th percentile":a.p05,"95th percentile":a.p95}))
a=c[c.period.eq("all")&c.scale.eq("mm")&c.method.eq("pearson")]
supp+="\n\n### Pearson correlations of precipitation totals\n\n"+table(a[["window_a","window_b","r"]].round(3))
a=d[d.period.eq("exclude2022")&d.outcome.eq("all")&d.covariance.eq("week")]
supp+="\n\n### Continuous contrasts versus zero precipitation\n\n"+table(pd.DataFrame({"Window":a.window,"mm":a.dose_mm,"IRR (95% CI)":[ir(r) for _,r in a.iterrows()],"Holm p (coefficient)":a.coefficient_holm_p.map(pval),"Within positive p99":a.within_positive_p99}))
a=i[i.spec.eq("interaction")&i.covariance.eq("week")&i.term.eq("wind_x_wet")]
supp+="\n\n### Exploratory wind interaction\n\n"+table(pd.DataFrame({"Sample":a.period,"Outcome":a.outcome,"Ratio (95% CI)":[ir(r) for _,r in a.iterrows()],"Holm p":a.holm_p.map(pval)}))
a=j[j.covariance.eq("week")&j.term.eq("wet_same")]
supp+="\n\n### 2023 adaptive grid deletion\n\n"+table(pd.DataFrame({"Outcome":a.outcome,"Deleted grids":a.deleted,"Collisions":a.events,"IRR (95% CI)":[ir(r) for _,r in a.iterrows()],"Holm p":a.holm_p.map(pval)}))
supp+="\n\nFull annual distributions, correlation scales, conditional wind effects and grid rankings are in Evidence/descriptives and Evidence/wind_influence. Invalid covariance records are retained in CSVs.\n"
(P/"Supplementary_Materials.md").write_text(supp)
response=Path("manuscript/V15_4_original_review_reconciliation.md").read_text()
response=response.replace("V15.4 Original reviewer report reconciliation","V16.0 Response to reviewers — author-review draft")
response=response.replace("Police weather/surface proxy, all-window descriptive proportions and formal gauge validation outstanding.","All-window descriptive proportions completed (Table 4); police proxy and formal gauge validation outstanding.")
response=response.replace("Actual extreme frequencies and sea-dominated-grid collision counts require descriptive audit; no native ERA5 land-sea mask.","Extreme frequencies and coastal counts now reported; no native ERA5 land-sea mask.")
response=response.replace("Explicitly report historical 3–6 h log-dose IRR 0.955 (0.930–0.981; Holm p=0.0068) as specification-specific; provide interpretable continuous-dose contrasts.","Continuous contrasts now reported; historical 3–6 h negative coefficient (IRR 0.955, Holm p=.0068) is reviewer-reported and requires source verification. Corrected 2-mm contrast 0.954970, coefficient Holm p=.150373.")
response=response.replace("2023 grid influence diagnostic and original annual interaction family clarification remain; exclusion alone does not explain wide intervals.","2023 grid influence deletion refits completed; none survives Holm. Original annual interaction family clarification remains.")
response=response.replace("Provide matched-hour descriptive proportions and model-associated conditional count redistribution if useful; decline causal attributable burden without exposure denominator or identification assumptions.","Matched-hour proportions and wet collision counts now in Table 4; no causal attributable burden without identification assumptions.")
response=response.replace("Wind-by-precipitation interactions and annual exposure distributions pending.","Wind-by-precipitation interaction and annual exposure distributions completed; pooled Holm p=.005971, exclude-2022 p=.086988. No established explanatory mechanism.")
response=response.replace("Human visual review outstanding; new plot uses log scale with narrower data-supported range, not the requested linear scale.","Figure 1 revised to linear axis including all intervals, filled points for Holm significance; human visual review outstanding.")
response=response.replace("Exposure descriptive table, citation [24] and full metadata/claim verification pending.","Exposure table completed; citation [24] and full metadata/claim verification pending.")
response=response.split("## Priority before candidate freeze")[0]+"## Remaining author and scientific review\nThis is a candidate, not a submission-ready response. Unresolved requests are explicitly retained above.\n"
(P/"Response_to_Reviewers.md").write_text(response)
(P/"README.txt").write_text("V16.0 author-review candidate. Includes verified V15.5A–G additions, linear timing plot, four main tables and updated original-review matrix. Not submission-ready: police weather/surface proxy, independent gauge validation, non-pedestrian control outcome, speed-limit stratification, historical specification curve, citation verification (including uncited [24]), visual review, author declarations and permanent archive/license review remain open. No raw event panel redistributed.\n")
for path in ["src/revision_exposure_descriptives.py","src/revision_wind_influence.py","src/build_submission_v16.py"]:
    shutil.copyfile(path,P/"Reproducibility/src"/Path(path).name)
for path in Path(".github/workflows").glob("*v15-5*.yml"):
    shutil.copyfile(path,P/"Reproducibility/workflows"/path.name)
for stem in ["Manuscript","Supplementary_Materials","Response_to_Reviewers","Cover_Letter"]:
    subprocess.run(["pandoc",stem+".md","-o",stem+".docx"],cwd=P,check=True)
    with zipfile.ZipFile(P/(stem+".docx")) as z:
        check(stem+" Word CRC",z.testzip() is None)
        root=ET.fromstring(z.read("word/document.xml"))
        ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        if stem=="Manuscript":
            check("four embedded figures",len(root.findall(".//w:drawing",ns))==4)
            check("four editable tables",len(root.findall(".//w:tbl",ns))==4)
    (P/(stem+".pdf")).unlink(missing_ok=True)
    subprocess.run(["libreoffice","-env:UserInstallation=file:///tmp/v16-lo","--headless","--convert-to","pdf","--outdir",str(P.resolve()),str((P/(stem+".docx")).resolve())],check=True)
    with fitz.open(P/(stem+".pdf")) as doc:
        check(stem+" PDF pages",len(doc)>0)
        for idx,page in enumerate(doc):
            check(stem+" nonblank "+str(idx+1),bool(page.get_text().strip()) or bool(page.get_image_info()))
            check(stem+" bounds "+str(idx+1),all(b[0]>=-1 and b[1]>=-1 and b[2]<=page.rect.width+1 and b[3]<=page.rect.height+1 for b in page.get_text("blocks")))
            if stem=="Manuscript":
                out=Path("v16_page_previews");out.mkdir(exist_ok=True)
                page.get_pixmap(matrix=fitz.Matrix(1.1,1.1),alpha=False).save(out/f"page_{idx+1:02d}.png")
check("figure numbering",re.findall(r"!\[Figure (\d+)\.",body)==["1","2","3","4"])
check("table numbering",re.findall(r"\*\*Table (\d+)\.",body)==["1","2","3","4"])
(P/"V16_quality_audit.json").write_text(json.dumps(dict(passed=len(checks),checks=checks,limitations=["Automated candidate integrity only, not claim-level citation or visual approval.","Unresolved original reviewer requests and author declarations retained."]),indent=2))
manifest={str(p.relative_to(P)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(P.rglob("*")) if p.is_file() and p.name!="SHA256_manifest.json"}
(P/"SHA256_manifest.json").write_text(json.dumps(manifest,indent=2))
with zipfile.ZipFile("Weather_Pedestrian_II_V16.0_candidate.zip","w",zipfile.ZIP_DEFLATED) as z:
    for p in sorted(P.rglob("*")):
        if p.is_file():z.write(p,p.relative_to(P.parent))
with zipfile.ZipFile("Weather_Pedestrian_II_V16.0_candidate.zip") as z:assert z.testzip() is None
print("V16 PASSED",len(checks),"checks;",len(manifest)+1,"files")
