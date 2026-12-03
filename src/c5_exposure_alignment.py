import json,math,hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import t as student_t, chi2
from statsmodels.stats.multitest import multipletests
from statsmodels.discrete.conditional_models import ConditionalPoisson

def fit_all(sub,cols):
    x=sub[cols].to_numpy(dtype=float); y=sub["count"].to_numpy(dtype=float)
    # Vectorized ragged strata padded to a common width, with zero probability for padding.
    groups=list(sub.groupby("stratum",sort=False).indices.values())
    width=max(map(len,groups)); n=len(groups); k=len(cols)
    X=np.zeros((n,width,k)); Y=np.zeros((n,width)); mask=np.zeros((n,width),dtype=bool)
    gids=[]
    for i,idx in enumerate(groups):
        X[i,:len(idx)]=x[idx]; Y[i,:len(idx)]=y[idx]; mask[i,:len(idx)]=True
        gids.append(sub.iloc[idx[0]].grid)
    totals=Y.sum(axis=1); assert (totals>0).all()
    def evaluate(beta):
        eta=X@beta
        z=np.where(mask,eta,-np.inf); mx=z.max(axis=1)
        p=np.exp(z-mx[:,None]); den=p.sum(axis=1); p/=den[:,None]
        ll=(Y*eta).sum()-np.sum(totals*(mx+np.log(den)))
        score=np.einsum("ij,ijk->ik",Y-totals[:,None]*p,X)
        return ll,score,p
    scale=float(totals.sum())
    def objective(beta):
        ll,score,_=evaluate(beta)
        return -ll/scale,-score.sum(axis=0)/scale
    opt=minimize(objective,np.zeros(k),jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":300})
    beta=opt.x; ll,score,p=evaluate(beta)
    grad=float(np.max(np.abs(score.sum(axis=0)))/scale)
    assert grad<1e-7 and np.isfinite(beta).all(),str(opt.message)
    centered=X-np.einsum("ij,ijk->ik",p,X)[:,None,:]
    info=np.einsum("i,ij,ijk,ijl->kl",totals,p,centered,centered)
    bread=np.linalg.inv(info); assert np.linalg.eigvalsh(info).min()>0
    bygrid=defaultdict(lambda:np.zeros(k))
    for g,v in zip(gids,score):bygrid[g]+=v
    G=len(bygrid); assert G>1
    cov=G/(G-1)*bread@sum(np.outer(v,v) for v in bygrid.values())@bread
    return beta,bread,cov,G,grad

panels=[]; manifests=[]
for year in (2021,2022,2023,2024,2025):
    seen=set()
    for batch in range(10):
        stem=f"occurrence_o4_{year}_{batch:02d}"
        p=Path("parts")/(stem+".csv.gz")
        m=json.loads((Path("parts")/(stem+".json")).read_text())
        assert m["year"]==year and m["batch"]==batch
        assert hashlib.sha256(p.read_bytes()).hexdigest()==m["panel_sha256"]
        grids={tuple(g) for g in m["grids"]}
        assert len(grids)==20 and not seen.intersection(grids)
        seen.update(grids)
        q=pd.read_csv(p)
        assert q.year.eq(year).all() and len(q)==m["hours"] and q["count"].sum()==m["collisions"] and q.ksi_count.sum()==m["ksi_collisions"]
        assert set(q.grid).issubset({str(g) for g in grids})
        panels.append(q);manifests.append(m)
    assert len(seen)==200
d=pd.concat(panels,ignore_index=True)
assert d.groupby("year")["count"].sum().to_dict()=={2021:14450,2022:17011,2023:16705,2024:16657,2025:17214}
assert d["count"].sum()==82037
assert (d.ksi_count<=d["count"]).all()
assert not d.duplicated(["grid","utc_hour"]).any()
for name,arr in [("r01",d.rain1),("r13",d.rain3-d.rain1),("r36",d.rain6-d.rain3),("r624",d.rain24-d.rain6)]:
    assert arr.min()>-1e-8
    d[name]=arr.clip(lower=0)
    d["wet_"+name]=(d[name]>=.1-1e-9).astype(int)
    d["log_"+name]=np.log1p(d[name])
assert np.allclose(d[["r01","r13","r36","r624"]].sum(axis=1),d.rain24)
control=["temp5","hot","cold","wind5","wind_ext"]
wet=["wet_r01","wet_r13","wet_r36","wet_r624"]
dose=["log_r01","log_r13","log_r36","log_r624"]
events=pd.DataFrame(json.loads(Path("occurrence_events.json").read_text()))
assert len(events)==82037 and not events.duplicated(["year","collision"]).any()
events["grid"]=events.grid.map(lambda g:str(tuple(g)))
events["utc_hour"]=pd.to_datetime(events.utc_hour,utc=True)
d["utc_hour"]=pd.to_datetime(d.utc_hour,utc=True)
keys=["year","grid","utc_hour"]
weather=["temp5","wind5","rain1","rain3","rain6","rain24","hot","cold","wind_ext"]
q=events.merge(d[keys+weather+["count","ksi_count"]],on=keys,how="left",validate="many_to_one",indicator=True)
assert q._merge.eq("both").all()
agg=q.groupby(keys).agg(n=("collision","size"),k=("any_ksi","sum")).reset_index()
check=agg.merge(d[keys+["count","ksi_count"]],on=keys,validate="one_to_one")
assert (check.n==check["count"]).all() and (check.k==check.ksi_count).all()
rows=[]
for p in sorted(Path("cohorts").glob("cohort_*.json")):
    for r in json.loads(p.read_text()):
        rows.append(dict(r,year=int(r.get("year",2022)),grid=str((r["grid_lat"],r["grid_lon"]))))
c=pd.DataFrame(rows)
assert len(c)==94367 and not c.duplicated(["year","collision","casualty"]).any()
v=c.merge(q[["year","collision","grid","utc_hour","pedestrian_casualties","any_ksi"]+weather],on=["year","collision"],suffixes=("_severity","_occ"),how="inner",validate="many_to_one")
assert len(v)==85336
assert v.grid_severity.eq(v.grid_occ).all()
# Cohort UTC hour is an integer; merged timestamp has suffix _occ.
assert (v.utc_hour_occ.dt.month==v.utc_month).all()
assert (v.utc_hour_occ.dt.hour==v.utc_hour_severity).all()
pairs={"temperature":("temperature","temp5",5),"wind":("wind","wind5",5)}
for n in (1,3,6,24):pairs[f"rain{n}"]=(f"precipitation_{n}h",f"rain{n}",1)
out={"annual":{},"note":"Compare independently requested monthly casualty weather with yearly occurrence weather at identical grid and UTC hour; report differences rather than assuming agreement. No correction or filtering by outcome."}
for year in range(2021,2026):
    a=v[v.year==year]
    report={"casualties":len(a),"collisions":int(a.collision.nunique()),"variables":{}}
    for k,(left,right,scale) in pairs.items():
        delta=a[left].to_numpy()-a[right].to_numpy()*scale
        assert np.isfinite(delta).all()
        report["variables"][k]={"mean_difference":float(delta.mean()),"mae":float(abs(delta).mean()),"max_abs":float(abs(delta).max()),"n_diff_gt_1e_6":int((abs(delta)>1e-6).sum()),"n_diff_gt_0_1":int((abs(delta)>.1).sum())}
    report["wind_case_mean"]=float(a.wind.mean())
    report["wind_occurrence_case_mean"]=float((a.wind5*5).mean())
    report["wet_disagreement"]=int(((a.precipitation_1h>=.1-1e-9)!=(a.rain1>=.1-1e-9)).sum())
    out["annual"][str(year)]=report
Path("c5_exposure_alignment.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
