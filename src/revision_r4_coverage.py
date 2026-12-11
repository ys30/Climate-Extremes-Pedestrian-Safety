import pandas as pd
import numpy as np
import hashlib,json
from pathlib import Path
p=Path("panel/revision_timing_full.csv.gz")
m=json.loads(Path("panel/revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(p.read_bytes()).hexdigest()==m["panel_sha256"]
a=Path("agreement/matched_panel.csv.gz")
am=json.loads(Path("agreement/manifest.json").read_text())
assert hashlib.sha256(a.read_bytes()).hexdigest()==am["matched_sha256"]
d=pd.read_csv(p);q=pd.read_csv(a).query("radius==20")
assert d.grid.nunique()==200 and q.grid.nunique()==94
print("PANEL COLUMNS",list(d.columns))
d=d[d.year==2024].copy()
assert d["count"].sum()==16657
d["covered"]=d.grid.isin(q.grid.unique())
out=Path("r4_coverage");out.mkdir(exist_ok=True)
rows=[]
for label,z in [("all",d),("covered",d[d.covered]),("uncovered",d[~d.covered])]:
    g=z.groupby("grid").agg(events=("count","sum"),hours=("count","size"),ksi=("ksi_count","sum"),rain=("rain_same","mean"))
    rec=dict(group=label,grids=len(g),hours=len(z),events=int(z["count"].sum()),ksi=int(z.ksi_count.sum()),events_per_matched_hour=z["count"].mean(),median_events_per_grid=g.events.median(),q25_events_per_grid=g.events.quantile(.25),q75_events_per_grid=g.events.quantile(.75),mean_rain=z.rain_same.mean(),median_grid_mean_rain=g.rain.median())
    for t in [.1,.2,.5,1,2,5]:rec["wet_ge_"+str(t)]=z.rain_same.ge(t-1e-9).mean()
    rows.append(rec)
pd.DataFrame(rows).to_csv(out/"coverage.csv",index=False)
# Explicitly detect existing urban/rural labels; no surrogate classification.
urban=[c for c in d.columns if any(s in c.lower() for s in ["urban","rural"])]
u=[]
for c in urban:
    for label,z in [("covered",d[d.covered]),("uncovered",d[~d.covered])]:
        for val,v in z.groupby(c,dropna=False):
            u.append(dict(variable=c,group=label,value=str(val),hours=len(v),events=int(v["count"].sum()),grids=v.grid.nunique()))
pd.DataFrame(u,columns=["variable","group","value","hours","events","grids"]).to_csv(out/"urban_available.csv",index=False)
print(pd.DataFrame(rows).to_string(index=False));print("URBAN VARIABLES",urban)
(out/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],matched_sha256=am["matched_sha256"],urban_variables=urban,notes=["2024 frozen event-conditioned matched panel, not all calendar hours or population exposure. Events per matched hour is descriptive, not population incidence. Covered grid means selected gauge within 20km, not complete hour coverage. Urban classification unavailable if no source field; no proxy used."]),indent=2))
