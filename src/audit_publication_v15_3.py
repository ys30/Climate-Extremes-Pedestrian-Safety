from pathlib import Path
import re,zipfile,json,hashlib,collections,subprocess
from xml.etree import ElementTree as ET
import fitz
with zipfile.ZipFile("Weather_Pedestrian_II_V15.2_candidate.zip") as z:
    assert z.testzip() is None
    assert all(not Path(n).is_absolute() and ".." not in Path(n).parts for n in z.namelist())
    z.extractall("v153")
P=Path("v153/V15_submission")
out=Path("publication_audit");out.mkdir(exist_ok=True)
checks=[];issues=[]
def record(name,passed,detail="",severity="error"):
    checks.append(dict(name=name,passed=bool(passed),detail=str(detail),severity=severity))
    if not passed:issues.append(checks[-1])
manifest=json.loads((P/"SHA256_manifest.json").read_text())
record("manifest coverage",set(manifest)=={str(p.relative_to(P)) for p in P.rglob("*") if p.is_file() and p.name!="SHA256_manifest.json"})
for name,digest in manifest.items():
    record("SHA256 "+name,hashlib.sha256((P/name).read_bytes()).hexdigest()==digest)
md=(P/"Manuscript.md").read_text()
body,ref=md.split("## References",1)
ref=ref.split("## Declarations",1)[0]
ids=[int(n) for n in re.findall(r"^\[(\d+)\]",ref,re.M)]
record("reference numbering",ids==list(range(1,30)),ids)
cited=set()
for group in re.findall(r"\[([0-9,–—\-\s]+)\]",body):
    for token in group.split(","):
        nums=[int(n) for n in re.findall(r"\d+",token)]
        if len(nums)==2:cited.update(range(nums[0],nums[1]+1))
        elif len(nums)==1:cited.add(nums[0])
record("citation targets exist",cited.issubset(ids),sorted(cited-set(ids)))
record("all references cited",set(ids)==cited,sorted(set(ids)-cited),"warning")
dois=re.findall(r"https?://doi\.org/([^\s<>]+)",ref,re.I)
record("DOI uniqueness",len({x.lower().rstrip(".,;") for x in dois})==len(dois),len(dois))
record("reference metadata not placeholder",not bool(re.search(r"metadata pending|TODO|\[unknown\]",ref,re.I)),severity="warning")
captions=re.findall(r"!\[Figure (\d+)\. ([^\]]+)\]\(([^)]+)\)",body)
record("figure caption sequence",[int(x[0]) for x in captions]==[1,2,3,4],captions)
for n,cap,path in captions:
    record("figure file "+n,(P/path).is_file(),path)
    record("figure narrative "+n,bool(re.search(r"\bFigure "+n+r"\b",re.sub(r"!\[[^\]]+\]\([^)]+\)","",body))))
tables=re.findall(r"\*\*Table (\d+)\.",body)
record("table caption sequence",tables==["1","2","3"],tables)
for n in tables:record("table CSV "+n,(P/"Tables"/f"Table_{n}.csv").is_file())
# Check reference range citations, not claim-level truth or publication status.
for term in ["82,037","25,529","1.060522","1.268414","1.365024","1.012102","1.028752"]:
    record("key result "+term,term in body)
ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
for stem in ["Manuscript","Supplementary_Materials","Response_to_Reviewers","Cover_Letter"]:
    with zipfile.ZipFile(P/(stem+".docx")) as z:
        record("Word CRC "+stem,z.testzip() is None)
        root=ET.fromstring(z.read("word/document.xml"))
        txt=" ".join(n.text or "" for n in root.findall(".//w:t",ns))
        record("Word text "+stem,len(txt)>100,len(txt))
        if stem=="Manuscript":
            record("embedded figures",len(root.findall(".//w:drawing",ns))==4)
            record("editable tables",len(root.findall(".//w:tbl",ns))==3)
        placeholders=re.findall(r"\[(?:confirm[^\]]*|Author[^\]]*|journal|[^\]]*pending[^\]]*)\]",txt,re.I)
        if placeholders:record("author/journal placeholders "+stem,False,placeholders,"warning")
# Render page thumbnails for human inspection; geometry checks are diagnostic only.
doc=fitz.open(P/"Manuscript.pdf")
page_report=[]
for i,page in enumerate(doc):
    text=page.get_text()
    blocks=page.get_text("blocks")
    overflow=[list(b[:4]) for b in blocks if b[0]<-1 or b[1]<-1 or b[2]>page.rect.width+1 or b[3]>page.rect.height+1]
    page_report.append(dict(page=i+1,characters=len(text),images=len(page.get_images()),overflow_blocks=overflow))
    record("PDF content bounds page "+str(i+1),not overflow,overflow)
    record("PDF nonblank page "+str(i+1),bool(text.strip()) or bool(page.get_images()))
    page.get_pixmap(matrix=fitz.Matrix(1.1,1.1),alpha=False).save(out/f"page_{i+1:02d}.png")
record("PDF has pages",len(doc)>0,len(doc))
report=dict(passed=sum(x["passed"] for x in checks),failed=sum(not x["passed"] for x in checks),blocking=sum(x["severity"]=="error" for x in issues),checks=checks,issues=issues,pages=page_report,limitations=["Automated structural and citation-number audit only; no claim-level reference verification.","Rendered page images require human visual inspection.","Independent station validation, original reviewer-letter reconciliation, author declarations and archival approval remain open."])
(out/"audit.json").write_text(json.dumps(report,indent=2))
print(json.dumps({k:v for k,v in report.items() if k!="checks"},indent=2))
# Publish diagnostics even if blocking issues are found; gate after upload in workflow.
(out/"gate.txt").write_text(str(report["blocking"]))
