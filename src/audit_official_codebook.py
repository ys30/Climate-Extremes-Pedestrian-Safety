import json,hashlib,urllib.request,io
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
url="https://assets.publishing.service.gov.uk/media/6ab2a71d997a4b2950cced58/dft-road-casualty-statistics-road-safety-open-dataset-data-guide-2025.xlsx"
with urllib.request.urlopen(url,timeout=90) as r: raw=r.read()
Path("official_data_guide.xlsx").write_bytes(raw)
wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
fields=["age_of_casualty","sex_of_casualty","speed_limit","road_type","light_conditions","urban_or_rural_area","casualty_severity","weather_conditions","police_force","road_surface_conditions","junction_detail","junction_control"]
sheets={}
for sh in wb:
    records=[list(row) for row in sh.values if any(v is not None for v in row)]
    sheets[sh.title]=records
    print(json.dumps({"sheet":sh.title,"rows":len(records),"preview":records[:5]},default=str))
    for i,row in enumerate(records):
        if any(any(f in str(v).lower().replace(" ","_") for f in fields) for v in row if v is not None):
            print(json.dumps({"sheet":sh.title,"row":i,"context":records[max(0,i-1):i+3]},default=str))
counts={}
for p in sorted(Path("cohorts").glob("cohort_*.json")):
    for r in json.loads(p.read_text()):
        y=int(r.get("year",2022));d=counts.setdefault(y,{f:Counter() for f in fields})
        for f in fields:
            key={"urban_or_rural_area":"rural","weather_conditions":"weather","casualty_severity":"ksi"}.get(f,f)
            d[f][str(r.get(key))]+=1
out={"source":url,"sha256":hashlib.sha256(raw).hexdigest(),"sheets":sheets,"counts":counts,"note":"casualty_severity inventory is derived binary KSI, not original severity codes; age is continuous. Workbook extraction is not yet semantic approval."}
Path("official_codebook_audit.json").write_text(json.dumps(out,default=str,indent=2))
print(json.dumps({"source":url,"sha256":out["sha256"],"counts":{y:{f:dict(c) for f,c in d.items() if f!="age_of_casualty" and f!="police_force"} for y,d in counts.items()}},default=str))
