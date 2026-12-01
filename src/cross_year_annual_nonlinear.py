import json,math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor
b=json.loads(Path("climate_c4.json").read_text())
assert b["reference"]=="1991-2020" and not b["errors"] and len(b["grids"])==100
assert all(g["complete_years"]==30 and len(g["statistics"])==288 for g in b["grids"])
lookup={(tuple(g["grid"]),s["month"],s["utc_hour"]):s for g in b["grids"] for s in g["statistics"]}
rows=[]
raw=[]
for p in sorted(Path("cohorts").glob("cohort_*.json")):
    for r in json.loads(p.read_text()):
        year=int(r.get("year",2022))
        assert year in (2021,2022,2023) and 1<=r['month']<=12
        raw.append((year,r["month"],r["collision"],r["casualty"]))
        g=(r["grid_lat"],r["grid_lon"])
        s=lookup.get((g,r["utc_month"],r["utc_hour"]))
        if s is None:continue
        t=s["temperature_2m"]
        rows.append(dict(r,year=year,grid=str(g),anomaly5=(r["temperature"]-t["mean"])/5,temp5=r["temperature"]/5,hot=int(r["temperature"]>t["p95"]),cold=int(r["temperature"]<t["p05"])))
assert len(raw)==55219 and len(set(raw))==len(raw)
from collections import Counter
assert Counter((r[0],r[1]) for r in raw)=={(2021,1):872,(2021,2):750,(2021,3):1112,(2021,4):1321,(2021,5):1423,(2021,6):1490,(2021,7):1360,(2021,8):1243,(2021,9):1642,(2021,10):1717,(2021,11):2003,(2021,12):1713,(2022,1):1802,(2022,2):1530,(2022,3):1795,(2022,4):1286,(2022,5):1554,(2022,6):1516,(2022,7):1407,(2022,8):1291,(2022,9):1488,(2022,10):1815,(2022,11):2042,(2022,12):1796,(2023,1):1953,(2023,2):1395,(2023,3):1624,(2023,4):1323,(2023,5):1505,(2023,6):1605,(2023,7):1469,(2023,8):1257,(2023,9):1508,(2023,10):1720,(2023,11):1966,(2023,12):1926}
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
assert len(d)==38906 and int(d.ksi.sum())==12067
from scipy.stats import chi2
from patsy import build_design_matrices
from statsmodels.stats.multitest import multipletests
out={"n":len(d),"models":{},"note":"Exploratory nonlinear association; separate absolute-temperature and local-anomaly models to avoid collinearity. Curves are contrasts to median exposure, not causal interventions."}
for label,sub,extra in [("pooled",d,""),("grid_fe",d[~d.grid.isin(sparse)].copy()," + C(grid)")]:
    out["models"][label]={}
    for exposure in ("temp5","anomaly5"):
        linear=base+" + C(year) + "+exposure+extra
        nonlinear=base+" + C(year) + bs("+exposure+",df=4,degree=3)"+extra
        m0=smf.logit(linear,sub).fit(disp=False,maxiter=150)
        m=smf.logit(nonlinear,sub).fit(disp=False,maxiter=150,cov_type="cluster",cov_kwds={"groups":sub.grid},use_t=True)
        assert m0.mle_retvals["converged"] and m.mle_retvals["converged"] and m.nobs==len(sub)
        from scipy.stats import t
        crit=t.ppf(.975,sub.grid.nunique()-1)
        # Test departure from linearity using spline second differences on an equally spaced grid.
        names=list(m.params.index)
        cols=[i for i,k in enumerate(names) if k.startswith("bs(")]
        assert len(cols)==4
        info=m.model.data.design_info
        vals=np.linspace(float(sub[exposure].min()),float(sub[exposure].max()),21)
        frame=pd.concat([sub.iloc[[0]]]*len(vals),ignore_index=True)
        frame[exposure]=vals
        design=np.asarray(build_design_matrices([info],frame)[0])
        D=np.diff(design,n=2,axis=0)
        _,sv,V=np.linalg.svd(D,full_matrices=False)
        rank=int((sv>sv[0]*1e-8).sum())
        assert rank==3
        R=V[:rank]
        beta=m.params.to_numpy();cov=m.cov_params().to_numpy()
        z=R@beta;vc=R@cov@R.T
        stat=float(z@np.linalg.solve(vc,z))
        q=np.quantile(sub[exposure],[.01,.05,.10,.25,.50,.75,.90,.95,.99])
        frame=pd.concat([sub.iloc[[0]]]*len(q),ignore_index=True);frame[exposure]=q
        X=np.asarray(build_design_matrices([info],frame)[0]);curve=[]
        for value,c in zip(q,X-X[4]):
            est=float(c@beta);se=float(np.sqrt(max(0,c@cov@c)))
            curve.append({"degrees_C":float(value*5),"OR":math.exp(est),"lo":math.exp(est-crit*se),"hi":math.exp(est+crit*se)})
        out["models"][label][exposure]={"n":len(sub),"grids":int(sub.grid.nunique()),"linear_aic":float(m0.aic),"spline_aic":float(m.aic),"wald_nonlinearity":stat,"df":rank,"p":float(chi2.sf(stat,rank)),"curve":curve}
    tests=out["models"][label]
    for k,p in zip(tests,multipletests([v["p"] for v in tests.values()],method="holm")[1]):tests[k]["holm_p"]=float(p)
Path("cross_year_annual_nonlinear.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
