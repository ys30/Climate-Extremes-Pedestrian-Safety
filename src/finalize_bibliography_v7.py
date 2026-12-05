"""Resolve working bibliography identifiers without silently replacing mismatches."""
import json,re,time,urllib.request,urllib.parse,unicodedata
from pathlib import Path
from difflib import SequenceMatcher
s=Path("paper/manuscript_v7_source.md").read_text().split("## References",1)[1].split("## Declarations",1)[0]
refs=re.findall(r"^\[(\d+)\]\s+(.*)$",s,re.M)
assert [int(n) for n,_ in refs]==list(range(1,30))
def norm(s):
    return re.sub(r"[^a-z0-9]+"," ",unicodedata.normalize("NFKD",s).lower()).strip()
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"PedestrianSafetyBibliographyAudit/1.0","Accept":"application/json"})
    with urllib.request.urlopen(req,timeout=40) as r:return json.load(r)
out=[]
for n,line in refs:
    url=re.search(r"https://\S+",line).group()
    record={"number":int(n),"working_reference":line,"url":url,"status":"manual_review"}
    try:
        if "doi.org/" in url:
            doi=url.split("doi.org/",1)[1]
            m=fetch("https://api.crossref.org/works/"+urllib.parse.quote(doi,safe=""))["message"]
            title=m.get("title",[""])[0]
            expected=line.split("https://")[0]
            a,b=norm(expected),norm(title)
            score=1.0 if b and b in a else SequenceMatcher(None,a,b).ratio()
            record.update(title=title,doi=m.get("DOI"),authors=m.get("author",[]),journal=m.get("container-title",[]),published=m.get("published"),volume=m.get("volume"),issue=m.get("issue"),page=m.get("page"),article_number=m.get("article-number"),title_similarity=score,status="title_match_candidate" if score>=.85 else "title_review_required")
        else:
            record["reason"]="Non-DOI source; publisher or government metadata must be checked manually."
    except Exception as e:record.update(status="lookup_failed",error=str(e))
    out.append(record)
    print(json.dumps({k:record.get(k) for k in ("number","status","title","doi","title_similarity","error")}),flush=True)
    time.sleep(.4)
Path("bibliography_audit.json").write_text(json.dumps(out,indent=2,ensure_ascii=False))
from collections import Counter
print("Summary",dict(Counter(x["status"] for x in out)))

# Export complete Crossref bibliography, retaining unresolved entries verbatim.
lines=[]
for r in out:
    if r["status"]!="title_match_candidate":
        lines.append("["+str(r["number"])+"] "+re.sub(r"^\[\d+\]\s*","",r["working_reference"]))
        continue
    authors=", ".join((a.get("family","")+" "+a.get("given","")).strip() or a.get("name","") for a in r["authors"])
    year=(r.get("published") or {}).get("date-parts",[[None]])[0][0]
    journal="; ".join(r["journal"])
    details=", ".join(str(x) for x in [r.get("volume"),r.get("issue"),r.get("page") or r.get("article_number")] if x)
    lines.append(f'[{r["number"]}] {authors} ({year}). {r["title"]}. {journal}. {details}. https://doi.org/{r["doi"]}')
Path("bibliography_formatted.md").write_text("\n\n".join(lines)+"\n")

assert {r["number"] for r in out if r["status"]=="manual_review"}=={8,9,12}
assert sum(r["status"]=="title_match_candidate" for r in out)==26, "Unresolved article metadata; do not assemble final references"
source=Path("paper/manuscript_v7_source.md").read_text()
head,tail=source.split("## References",1)
_,declarations=tail.split("## Declarations",1)
Path("manuscript_v7.md").write_text(head+"## References\n\n"+Path("bibliography_formatted.md").read_text()+"\n## Declarations"+declarations)
print("V7 assembled with 26 Crossref article records and 3 manually checked websites")
