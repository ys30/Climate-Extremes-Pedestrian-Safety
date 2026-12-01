import json,math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor
b=json.loads(Path("climate_c5.json").read_text())
assert b["reference"]=="1991-2020" and not b["errors"] and len(b["grids"])==200
assert all(g["complete_years"]==30 and len(g["statistics"])==288 for g in b["grids"])
lookup={(tuple(g["grid"]),s["month"],s["utc_hour"]):s for g in b["grids"] for s in g["statistics"]}
rows=[]
raw=[]
for p in sorted(Path("cohorts").glob("cohort_*.json")):
    for r in json.loads(p.read_text()):
        year=int(r.get("year",2022))
        assert year in (2021,2022,2023,2024,2025) and 1<=r['month']<=12
        raw.append((year,r["month"],r["collision"],r["casualty"]))
        g=(r["grid_lat"],r["grid_lon"])
        s=lookup.get((g,r["utc_month"],r["utc_hour"]))
        if s is None:continue
        t=s["temperature_2m"]
        p=s["wet_p95_mm"]
        wind_ext=int(r["wind"]>s["wind_speed_10m"]["p95"])
        precip_ext=int(r["precipitation_1h"]>=0.1-1e-9 and r["precipitation_1h"]>p) if p is not None else None
        rows.append(dict(r,wind_ext=wind_ext,precip_ext=precip_ext,year=year,grid=str(g),anomaly5=(r["temperature"]-t["mean"])/5,temp5=r["temperature"]/5,hot=int(r["temperature"]>t["p95"]),cold=int(r["temperature"]<t["p05"])))
assert len(raw)==94367 and len(set(raw))==len(raw)
from collections import Counter
assert Counter((r[0],r[1]) for r in raw)=={(2021,1):872,(2021,2):750,(2021,3):1112,(2021,4):1321,(2021,5):1423,(2021,6):1490,(2021,7):1360,(2021,8):1243,(2021,9):1642,(2021,10):1717,(2021,11):2003,(2021,12):1713,(2022,1):1802,(2022,2):1530,(2022,3):1795,(2022,4):1286,(2022,5):1554,(2022,6):1516,(2022,7):1407,(2022,8):1291,(2022,9):1488,(2022,10):1815,(2022,11):2042,(2022,12):1796,(2023,1):1953,(2023,2):1395,(2023,3):1624,(2023,4):1323,(2023,5):1505,(2023,6):1605,(2023,7):1469,(2023,8):1257,(2023,9):1508,(2023,10):1720,(2023,11):1966,(2023,12):1926,(2024,1):1906,(2024,2):1550,(2024,3):1558,(2024,4):1308,(2024,5):1544,(2024,6):1495,(2024,7):1393,(2024,8):1177,(2024,9):1708,(2024,10):1776,(2024,11):1936,(2024,12):1821,(2025,1):1837,(2025,2):1561,(2025,3):1659,(2025,4):1477,(2025,5):1699,(2025,6):1498,(2025,7):1404,(2025,8):1217,(2025,9):1619,(2025,10):1657,(2025,11):2170,(2025,12):2178}
assert len({(r[0],r[2],r[3]) for r in raw})==len(raw)
coverage=pd.DataFrame(rows).groupby(["year","month"]).ksi.agg(["size","sum"]).reset_index().to_dict("records")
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
d["collision_year"]=d.year.astype(str)+":"+d.collision.astype(str)
assert len(d)==80755 and int(d.ksi.sum())==25355
from statsmodels.stats.multitest import multipletests
out={"n_before_precip_threshold_filter":len(d),"models":{},"note":"Exploratory conditional KSI analysis. Wet-hour precipitation percentile conditional on wet hours >=0.1 mm; strict exceedance. Compound interaction tests conditional on main effects; no causal interpretation."}
d=d[d.precip_ext.notna()].copy()
d["precip_ext"]=d.precip_ext.astype(int)
counts=d.groupby("grid").ksi.agg(["size","sum"])
sparse=counts.index[(counts["sum"]<5)|((counts["size"]-counts["sum"])<5)].tolist()
for label,sub,extra in [("pooled",d,""),("grid_fe",d[~d.grid.isin(sparse)].copy()," + C(grid)")]:
    formula=base+" + C(year) + temp5 + hot + cold + wind_ext + precip_ext"+extra
    res={}
    for kind,form,terms in [("main",formula,["wind_ext","precip_ext"]),("compound",formula+" + hot:wind_ext + cold:wind_ext + precip_ext:wind_ext",["hot:wind_ext","cold:wind_ext","precip_ext:wind_ext"])]:
        m=smf.logit(form,sub).fit(disp=False,maxiter=150,cov_type="cluster",cov_kwds={"groups":sub.grid},use_t=True)
        assert m.mle_retvals["converged"] and m.nobs==len(sub)
        ci=m.conf_int()
        effects={k:{"OR":math.exp(m.params[k]),"lo":math.exp(ci.loc[k,0]),"hi":math.exp(ci.loc[k,1]),"p":float(m.pvalues[k])} for k in terms}
        for k,p in zip(terms,multipletests([effects[k]["p"] for k in terms],method="holm")[1]):effects[k]["holm_p"]=float(p)
        res[kind]={"aic":float(m.aic),"terms":effects}
    cells={}
    for e in ("hot","cold","precip_ext"):
        cells[e]=sub.groupby([e,"wind_ext"]).ksi.agg(["size","sum"]).reset_index().to_dict("records")
    out["models"][label]={"n":len(sub),"ksi":int(sub.ksi.sum()),"grids":int(sub.grid.nunique()),"models":res,"cells":cells}
Path("cross_year_c5_compound.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
