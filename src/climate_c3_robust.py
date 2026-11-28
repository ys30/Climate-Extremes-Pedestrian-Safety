import json,math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor
b=json.loads(Path("climate_c3.json").read_text())
assert b["reference"]=="1991-2020" and not b["errors"] and len(b["grids"])==50
assert all(g["complete_years"]==30 and len(g["statistics"])==288 for g in b["grids"])
lookup={(tuple(g["grid"]),s["month"],s["utc_hour"]):s for g in b["grids"] for s in g["statistics"]}
rows=[]
for p in sorted(Path("cohorts").glob("cohort_*.json")):
    for r in json.loads(p.read_text()):
        g=(r["grid_lat"],r["grid_lon"])
        s=lookup.get((g,r["utc_month"],r["utc_hour"]))
        if s is None:continue
        t=s["temperature_2m"]
        rows.append(dict(r,grid=str(g),anomaly5=(r["temperature"]-t["mean"])/5,temp5=r["temperature"]/5,hot=int(r["temperature"]>t["p95"]),cold=int(r["temperature"]<t["p05"])))
assert len(rows)==12179
assert sum(str(r["rural"])=="1" for r in rows)==11408
assert sum(str(r["rural"])=="2" for r in rows)==771
d=pd.DataFrame(rows)
d["age"]=pd.to_numeric(d.age_of_casualty,errors="coerce")
d["speed"]=pd.to_numeric(d.speed_limit,errors="coerce")
masks={"area":d.rural.astype(str).isin(["1","2"]),"age":d.age.between(0,110),"sex":d.sex_of_casualty.astype(str).isin(["1","2"]),"speed":d.speed.isin([20,30,40,50,60,70]),"road":d.road_type.astype(str).isin(["1","2","3","6","7"]),"light":d.light_conditions.astype(str).isin(["1","4","5","6","7"])}
keep=pd.Series(True,index=d.index);flow={}
for k,v in masks.items():
    flow[k]=int((keep & ~v).sum());keep &=v
d=d[keep].copy()
d["rural_binary"]=(d.rural.astype(str)=="2").astype(int)
d["age10"]=d.age/10;d["speed_high"]=(d.speed>=40).astype(int)
d["single_road"]=(d.road_type.astype(str)=="6").astype(int)
d["dark"]=(d.light_conditions.astype(str)!="1").astype(int)
d["era_rain"]=(d.precipitation_1h>=0.1-1e-9).astype(int);d["wind5"]=d.wind/5
d["hour_sin"]=np.sin(2*np.pi*d.local_hour/24);d["hour_cos"]=np.cos(2*np.pi*d.local_hour/24)
# Pool very sparse grid levels only for this engineering pilot; report the mapping.
counts=d.groupby("grid").ksi.agg(["size","sum"])
sparse=counts.index[(counts["sum"]<5)|((counts["size"]-counts["sum"])<5)].tolist()
# Omit grid FE in main pilot rather than invent a shared geography. Fit FE sensitivity on supported grids separately later.
base="ksi ~ rural_binary + age10 + I(age10 ** 2) + C(sex_of_casualty) + speed_high + single_road + dark + C(month) + hour_sin + hour_cos + weekend + era_rain + wind5"
assert len(d)==11416 and d.ksi.sum()==3513
old={str(tuple(g)) for g in json.loads(Path("c3_plan.json").read_text())["existing"]}
d["new_grid"]=~d.grid.isin(old)
d["hot_rural"]=d.hot*d.rural_binary
out={"models":{},"samples":{},"note":"Exploratory, grid clusters assume independence across grids; new grids exclude C2 but share year and possible spatial dependence."}
samples={"all":d,"new_only":d[d.new_grid],"supported":d[~d.grid.isin(sparse)]}
for label,sub in samples.items():
    out["samples"][label]={"n":len(sub),"ksi":int(sub.ksi.sum()),"grids":int(sub.grid.nunique()),"cells":sub.groupby(["rural_binary","hot"]).ksi.agg(["size","sum"]).reset_index().to_dict("records")}
    formula=base+" + temp5 + hot + cold"
    specs=[("collision",formula,"collision"),("grid",formula,"grid")]
    if label=="supported":specs.append(("grid_fe",formula+" + C(grid)","grid"))
    if label=="all":specs.append(("interaction",formula+" + hot_rural","grid"))
    for name,form,cluster in specs:
        m=smf.logit(form,sub).fit(disp=False,maxiter=100,cov_type="cluster",cov_kwds={"groups":sub[cluster]},use_t=True)
        assert m.mle_retvals["converged"] and m.nobs==len(sub)
        ci=m.conf_int()
        terms={k:{"OR":math.exp(m.params[k]),"lo":math.exp(ci.loc[k,0]),"hi":math.exp(ci.loc[k,1]),"p":float(m.pvalues[k])} for k in ("hot","cold","temp5","hot_rural") if k in m.params}
        out["models"][label+"_"+name]={"terms":terms,"clusters":int(sub[cluster].nunique()),"aic":float(m.aic)}
Path("climate_c3_robust.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
