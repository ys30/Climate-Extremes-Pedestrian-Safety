import json,hashlib
from pathlib import Path
from collections import Counter
files=sorted(Path("cohorts").glob("cohort_*.json"))
assert len(files)==60
keys=set(); counts=Counter(); ksi=Counter(); manifest=[]
for p in files:
    raw=p.read_bytes(); rows=json.loads(raw)
    groups={(int(r.get("year",2022)),int(r["month"])) for r in rows}
    assert len(groups)==1
    y,m=groups.pop()
    for r in rows:
        key=(y,r["collision"],r["casualty"])
        assert key not in keys
        keys.add(key);counts[y]+=1;ksi[y]+=int(r["ksi"])
    manifest.append({"file":str(p),"year":y,"month":m,"n":len(rows),"sha256":hashlib.sha256(raw).hexdigest()})
assert len({(x["year"],x["month"]) for x in manifest})==60
assert counts=={2021:16646,2022:19322,2023:19251,2024:19172,2025:19976}
assert ksi=={2021:4954,2022:5905,2023:6112,2024:5913,2025:6194}
p=Path("climate_c5.json");raw=p.read_bytes();b=json.loads(raw)
assert b["reference"]=="1991-2020" and not b["errors"] and len(b["grids"])==200
assert len({tuple(g["grid"]) for g in b["grids"]})==200
assert all(g["complete_years"]==30 and len(g["statistics"])==288 and sum(x["n"] for x in g["statistics"])==262992 for g in b["grids"])
out={"monthly":manifest,"annual_counts":dict(counts),"annual_ksi":dict(ksi),"baseline_sha256":hashlib.sha256(raw).hexdigest(),"baseline_grids":200}
Path("cohort_archive_manifest.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
