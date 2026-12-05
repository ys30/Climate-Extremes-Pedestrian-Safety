"""Resolve working bibliography identifiers without silently replacing mismatches."""
import json,re,time,urllib.request,urllib.parse,unicodedata
from pathlib import Path
from difflib import SequenceMatcher
s=Path("paper/manuscript_v5.md").read_text().split("## References",1)[1].split("## Declarations",1)[0]
refs=re.findall(r"^\[(\d+)\]\s+(.*)$",s,re.M)
assert [int(n) for n,_ in refs]==list(range(1,28))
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
