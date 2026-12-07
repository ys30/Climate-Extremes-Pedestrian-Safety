from pathlib import Path
import json,hashlib,zipfile,subprocess,os,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
with zipfile.ZipFile("Weather_Pedestrian_II_V15.0_candidate.zip") as z:
    assert z.testzip() is None
    z.extractall("format_work")
P=Path("format_work/V15_submission")
E=P/"Evidence"
F=P/"Figures";F.mkdir(exist_ok=True)
T=P/"Tables";T.mkdir(exist_ok=True)
manifest=json.loads((P/"SHA256_manifest.json").read_text())
assert all(hashlib.sha256((P/k).read_bytes()).hexdigest()==v for k,v in manifest.items())
def read(n):
    paths=list(E.rglob(n));assert len(paths)==1,(n,paths)
    return pd.read_csv(paths[0])
def sel(d,**kw):
    for k,v in kw.items():d=d[d[k].eq(v)]
    return d.copy()
def forest(q,name,labels,estimate="IRR",xlabel="Incidence rate ratio (95% CI)"):
    assert len(q)==len(labels) and len(q)>0
    assert ((q.lo>0)&(q.lo<=q[estimate])&(q[estimate]<=q.hi)).all()
    fig,ax=plt.subplots(figsize=(7.2,max(2.8,.37*len(q)+1.4)))
    y=np.arange(len(q))[::-1];v=q[estimate].to_numpy()
    ax.errorbar(v,y,xerr=[v-q.lo.to_numpy(),q.hi.to_numpy()-v],fmt="o",color="#235778",capsize=3)
    ax.axvline(1,ls="--",color=".45",lw=1)
    ax.set_yticks(y,labels,fontsize=9);ax.set_xscale("log");ax.set_xlabel(xlabel)
    ax.spines[["top","right"]].set_visible(False);fig.tight_layout()
    for ext in ["png","pdf"]:fig.savefig(F/(name+"."+ext),dpi=300,bbox_inches="tight")
    plt.close(fig)
def mdtable(df):
    rows=[list(map(str,df.columns)),["---"]*len(df.columns)]+[[str(x) for x in row] for row in df.itertuples(index=False,name=None)]
    return "\n".join("| "+" | ".join(x)+" |" for x in rows)
def stats(q,est="IRR",p="holm_p"):
    return [f"{r[est]:.3f} ({r.lo:.3f}–{r.hi:.3f})" for _,r in q.iterrows()],[f"{x:.3g}" for x in q[p]]
names={"rain_light":"0.5–<1","rain_moderate":"1–<2","rain_strong":"2–<5"}
terms=list(names)
timing=read("revision_timing_models.csv")
a=timing[timing.model.isin(["all:all:M2_disjoint","exclude2022:all:M2_disjoint"]) & timing.covariance.eq("week") & timing.term.str.startswith("wet_")].copy()
forest(a,"Figure_1_timing",[m.split(":")[0]+" / "+k.replace("wet_","") for m,k in zip(a.model,a.term)])
dose=read("revision_future_dose_terms.csv")
b=sel(dose,outcome="all",spec="category",covariance="week")
b=b[b.period.isin(["all","exclude2022"]) & b.term.isin(terms)].copy()
assert len(b)==6
forest(b,"Figure_2_dose",[("All years" if p=="all" else "Exclude 2022")+" / "+names[k]+" mm/h" for p,k in zip(b.period,b.term)])
coast=read("revision_coastal_terms.csv")
calendar=read("revision_final_sensitivity_terms.csv")
h=read("revision_spatial_hac_terms.csv")
parts=[]
for label,q in [
    ("HAC 100 km",sel(h,period="exclude2022",outcome="all",spec="category_future",km=100)),
    ("Jan–Jul 2021 & holidays excluded",sel(calendar,period="exclude2022",outcome="all",spec="category_future",kind="jan_july2021_holidays",covariance="week")),
    ("Temperature >5 C",sel(calendar,period="exclude2022",outcome="all",spec="category_future",kind="cold_exclusion",cut=5,covariance="week")),
    ("Land fraction >=90%",sel(coast,period="exclude2022",outcome="all",spec="category_future",subset="land_fraction_90",covariance="week"))]:
    q=q[q.term.isin(terms)].copy();assert len(q)==3,label
    q["setting"]=label;parts.append(q)
c=pd.concat(parts,ignore_index=True)
forest(c,"Figure_3_robustness",[p+" / "+names[k] for p,k in zip(c.setting,c.term)])
s=read("revision_ksi_contrast_terms.csv")
d=sel(s,spec="binary_future",covariance="week",term="wet_same")
assert len(d)==3
forest(d,"Figure_4_severity",d.period.tolist(),estimate="ratio",xlabel="KSI / non-KSI incidence rate ratio (95% CI)")
table1=pd.DataFrame({"Year":[2021,2022,2023,2024,2025,"Total"],"Collisions":[14450,17011,16705,16657,17214,82037]})
assert sum(table1.Collisions.iloc[:5])==82037
v,p=stats(b);table2=pd.DataFrame({"Sample":b.period,"Intensity (mm/h)":b.term.map(names),"IRR (95% CI)":v,"Holm p":p})
contrast=read("revision_future_dose_contrasts.csv")
e=sel(contrast,outcome="all",spec="category",covariance="week") if "spec" in contrast.columns else sel(contrast,outcome="all",covariance="week")
e=e[e.period.isin(["all","exclude2022"])].copy()
assert len(e)==10,(len(e),e.columns)
v,p=stats(e,est="ratio")
table3=pd.DataFrame({"Sample":e.period,"Intensity":e.intensity,"IRR ratio (95% CI)":v,"Holm p":p})
for i,t in enumerate([table1,table2,table3],1):t.to_csv(T/f"Table_{i}.csv",index=False)
body=(P/"Manuscript.md").read_text()
def insert_before(marker,addition):
    global body
    assert body.count(marker)==1,marker
    body=body.replace(marker,addition+"\n\n"+marker,1)
def fig(n,caption):
    return f"![Figure {n}. {caption}](Figures/{['Figure_1_timing','Figure_2_dose','Figure_3_robustness','Figure_4_severity'][n-1]}.png){{width=95%}}"
insert_before("### Timing and annual sensitivity","**Table 1. Annual recorded pedestrian collision counts in the selected domain.**\n\n"+mdtable(table1))
insert_before("### Intensity and temporal contrasts","Figure 1 summarizes the disjoint-window estimates.\n\n"+fig(1,"Disjoint precipitation windows under grid/week covariance."))
insert_before("### Exploratory station comparison","The focal intensity estimates and direct temporal contrasts are shown in Figure 2 and Tables 2–3.\n\n"+fig(2,"Containing-hour intensity associations, adjusted for subsequent-hour intensity. Pointwise intervals.")+"\n\n**Table 2. Focal dose associations.**\n\n"+mdtable(table2)+"\n\n**Table 3. Containing-hour versus subsequent-hour contrasts.**\n\n"+mdtable(table3))
insert_before("### Temperature influence","Figure 4 reports the binary severity-group contrasts.\n\n"+fig(4,"KSI versus non-KSI occurrence association ratios."))
insert_before("## 4. Discussion","Selected robustness estimates excluding 2022 are summarized in Figure 3. The complete analyses, including non-significant and invalid estimates, are provided in the evidence files.\n\n"+fig(3,"Selected sensitivity estimates. Spatial HAC and grid/week intervals use distinct covariance methods."))
# Number figures by order of appearance: robustness becomes Figure 4, severity Figure 3.
body=body.replace("Figure 4 reports","Figure 3 reports").replace("![Figure 4.","![Figure 3.").replace("summarized in Figure 3.","summarized in Figure 4.").replace("![Figure 3. Selected","![Figure 4. Selected")
(P/"Manuscript.md").write_text(body)
supp=(P/"Supplementary_Materials.md").read_text()
supp+="\n\n## Selected robustness estimates\n\n"
v,p=stats(c)
supp+=mdtable(pd.DataFrame({"Setting":c.setting,"Intensity (mm/h)":c.term.map(names),"IRR (95% CI)":v,"Holm p":p}))
supp+="\n\n## Severity contrasts\n\n"
v,p=stats(d,est="ratio",p="holm_current")
supp+=mdtable(pd.DataFrame({"Sample":d.period,"Ratio (95% CI)":v,"Holm p":p}))
supp+="\n\nThe strict 25-km inland specification lacks valid two-way categorical estimates. Category severity contrasts have invalid joint two-way covariance; no numerical repair was applied. Full CSV evidence includes additional results and diagnostic records.\n"
(P/"Supplementary_Materials.md").write_text(supp)
(P/"README.txt").write_text((P/"README.txt").read_text()+"\nV15.2 adds four embedded figures and three editable main tables plus supplementary summary tables. Figure labels follow manuscript order (severity Figure 3, robustness Figure 4). Visual page review and full citation verification remain outstanding.\n")
for stem in ["Manuscript","Supplementary_Materials"]:
    subprocess.run(["pandoc",stem+".md","-o",stem+".docx"],cwd=P,check=True)
subprocess.run(["libreoffice","-env:UserInstallation=file:///tmp/v152-lo","--headless","--convert-to","pdf","--outdir",str(P.resolve()),str((P/"Manuscript.docx").resolve())],check=True)
from xml.etree import ElementTree as ET
with zipfile.ZipFile(P/"Manuscript.docx") as z:
    root=ET.fromstring(z.read("word/document.xml"))
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    assert len(root.findall(".//w:drawing",ns))==4
    assert len(root.findall(".//w:tbl",ns))==3
    assert z.testzip() is None
manifest={str(x.relative_to(P)):hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(P.rglob("*")) if x.is_file() and x.name!="SHA256_manifest.json"}
(P/"SHA256_manifest.json").write_text(json.dumps(manifest,indent=2))
with zipfile.ZipFile("Weather_Pedestrian_II_V15.2_candidate.zip","w",zipfile.ZIP_DEFLATED) as z:
    for path in sorted(P.rglob("*")):
        if path.is_file():z.write(path,path.relative_to(P.parent))
with zipfile.ZipFile("Weather_Pedestrian_II_V15.2_candidate.zip") as z:assert z.testzip() is None
print("V15.2 package:",len(manifest)+1,"files; four embedded drawings; three editable tables")
