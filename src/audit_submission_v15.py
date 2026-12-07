from pathlib import Path
import zipfile,hashlib,json,re
import numpy as np
import pandas as pd
from xml.etree import ElementTree as ET
archive=Path("Weather_Pedestrian_II_V15.0_candidate.zip")
checks=[]
def check(name,ok):
    checks.append(dict(name=name,passed=bool(ok)))
    assert ok,name
with zipfile.ZipFile(archive) as z:
    check("ZIP CRC",z.testzip() is None)
    names=z.namelist()
    check("unique paths",len(names)==len(set(names)))
    check("safe paths",all(not Path(n).is_absolute() and ".." not in Path(n).parts for n in names))
    z.extractall("audit_extracted")
P=Path("audit_extracted/V15_submission")
manifest=json.loads((P/"SHA256_manifest.json").read_text())
for name,digest in manifest.items():
    check("hash "+name,hashlib.sha256((P/name).read_bytes()).hexdigest()==digest)
check("manifest coverage",set(manifest)=={str(p.relative_to(P)) for p in P.rglob("*") if p.is_file() and p.name!="SHA256_manifest.json"})
for stem in ["Manuscript","Supplementary_Materials","Response_to_Reviewers","Cover_Letter"]:
    with zipfile.ZipFile(P/(stem+".docx")) as z:
        check("Word CRC "+stem,z.testzip() is None)
        root=ET.fromstring(z.read("word/document.xml"))
        ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        check("Word text "+stem,len(" ".join(n.text or "" for n in root.findall(".//w:t",ns)))>100)
check("PDF signature",(P/"Manuscript.pdf").read_bytes().startswith(b"%PDF-"))
E=P/"Evidence"
def read(name):
    p=list(E.rglob(name));assert len(p)==1,(name,p)
    return pd.read_csv(p[0])
def one(d,**kw):
    for k,v in kw.items():d=d[d[k].eq(v)]
    assert len(d)==1,(kw,len(d))
    return d.iloc[0]
def eq(a,b,cols):
    return all(np.isclose(float(a[c]),float(b[c]),atol=3e-6,rtol=3e-6) for c in cols)
k=read("revision_calendar_terms.csv")
f=read("revision_final_sensitivity_terms.csv")
c=read("revision_coastal_terms.csv")
t=read("revision_temperature_terms.csv")
s=read("revision_ksi_contrast_terms.csv")
for period in ["all","exclude2022"]:
    for outcome in ["all","ksi_collision"]:
        a=one(k,period=period,outcome=outcome,spec="binary_future",covariance="week",term="wet_same")
        b=one(f,period=period,outcome=outcome,spec="binary_future",covariance="week",term="wet_same",kind="threshold",cut=.1)
        check(f"threshold baseline {period} {outcome}",eq(a,b,["IRR","lo","hi","holm_p","events","hours"]))
        for spec,terms in [("binary_future",["wet_same","temp5"]),("category_future",["rain_light","rain_moderate","rain_strong"])]:
            for term in terms:
                a=one(k,period=period,outcome=outcome,spec=spec,covariance="grid",term=term)
                b=one(c,period=period,outcome=outcome,spec=spec,covariance="grid",subset="all",term=term)
                check(f"coast baseline {period} {outcome} {term}",eq(a,b,["IRR","lo","hi","holm_p","events","hours"]))
                b=one(t,period=period,outcome=outcome,spec=spec,covariance="grid",term=term)
                check(f"temperature baseline {period} {outcome} {term}",eq(a,b,["IRR","lo","hi","holm_p","events","hours"]))
for _,r in s.iterrows():
    check("KSI ratio "+str(r.period)+" "+str(r.spec)+" "+str(r.covariance)+" "+str(r.term),np.isclose(r.ratio,r.ksi_IRR/r.nonksi_IRR,rtol=1e-7))
for name,d in [("threshold",f),("coastal",c),("temperature",t),("KSI",s)]:
    field="ratio" if name=="KSI" else "IRR"
    q=d.dropna(subset=[field])
    check(name+" interval integrity",((q.lo>0)&(q.lo<=q[field])&(q[field]<=q.hi)&q.p.between(0,1)).all())
body=(P/"Manuscript.md").read_text()
for token in ["82,037","25,529","1.125226","1.453898","1.100824","1.028752","1.012102","0.063059"]:
    check("manuscript key token "+token,token in body)
report={"passed":len(checks),"checks":checks,"limitations":["Numerical baseline parity and archive integrity only; not a full scientific or citation audit.","PDF visual inspection and author declarations pending."]}
Path("v15_quality_audit.json").write_text(json.dumps(report,indent=2))
print("PASSED",len(checks))
