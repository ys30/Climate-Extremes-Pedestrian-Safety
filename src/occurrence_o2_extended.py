import json,hashlib,urllib.request,urllib.error,time
from pathlib import Path
from datetime import datetime,timedelta,timezone
from zoneinfo import ZoneInfo
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
from statsmodels.discrete.conditional_models import ConditionalPoisson
from scipy.optimize import minimize
from scipy.stats import norm, t as student_t
from statsmodels.stats.multitest import multipletests
from climate_batch_probe import params,url,VARIABLES,UNITS
zone=ZoneInfo("Europe/London")
events=json.loads(Path("occurrence_events.json").read_text())
assert len(events)==82037
b=json.loads(Path("climate_c5.json").read_text())
lookup={(tuple(g["grid"]),s["month"],s["utc_hour"]):s for g in b["grids"] for s in g["statistics"]}
counts=Counter(tuple(e["grid"]) for e in events if e["year"]==2022)
grids=sorted(counts,key=lambda g:(-counts[g],g))[:50]
assert len(grids)==50
rows=[];sources=[];case_total=0
for g in grids:
    u=url(params(*g,"2021-12-31","2023-01-01"))
    cache=Path("occurrence_weather_cache")
    cache.mkdir(exist_ok=True)
    path=cache/(hashlib.sha256(u.encode()).hexdigest()+".json")
    cached=path.exists()
    print(json.dumps({"grid":g,"cached":cached,"stage":"fetch"}),flush=True)
    if cached:
        raw=path.read_bytes()
    else:
        for attempt in range(4):
            try:
                with urllib.request.urlopen(u,timeout=150) as r:raw=r.read()
                break
            except urllib.error.HTTPError as e:
                if e.code<500 or attempt==3:raise
                print(f"HTTP {e.code}; retry {attempt+1}",flush=True)
                time.sleep(10*2**attempt)
            except (OSError,TimeoutError) as e:
                if attempt==3:raise
                print(f"Transport error {e!r}; retry {attempt+1}",flush=True)
                time.sleep(10*2**attempt)
    data=json.loads(raw);assert (data["latitude"],data["longitude"])==g and data["utc_offset_seconds"]==0
    h=data["hourly"];start=datetime(2021,12,31,tzinfo=timezone.utc)
    expected=[start+timedelta(hours=i) for i in range(367*24)]
    assert h["time"]==[t.replace(tzinfo=None).isoformat(timespec="minutes") for t in expected]
    for v in VARIABLES:
        assert data["hourly_units"][v]==UNITS[v] and len(h[v])==len(expected) and np.isfinite(h[v]).all()
        if v!="temperature_2m":assert min(h[v])>=0
    if not cached:
        tmp=path.with_suffix(".tmp");tmp.write_bytes(raw);tmp.replace(path)
    print(json.dumps({"grid":g,"stage":"validated","hours":len(expected)}),flush=True)
    selected=[e for e in events if e["year"]==2022 and tuple(e["grid"])==g]
    cs=Counter(datetime.fromisoformat(e["utc_hour"]) for e in selected)
    ks=Counter(datetime.fromisoformat(e["utc_hour"]) for e in selected if e["any_ksi"]==1)
    strata=defaultdict(list)
    for i,t in enumerate(expected):
        local=t.astimezone(zone)
        if local.year!=2022:continue
        naive=local.replace(tzinfo=None)
        candidates={naive.replace(tzinfo=zone,fold=k).astimezone(timezone.utc) for k in (0,1)}
        candidates={x for x in candidates if x.astimezone(zone).replace(tzinfo=None)==naive}
        if len(candidates)!=1:
            assert cs[t]==0
            continue
        k=(g,local.month,local.weekday(),local.hour)
        ref=lookup[(g,t.month,t.hour)]
        temp=h["temperature_2m"][i];wind=h["wind_speed_10m"][i]
        # Hourly precipitation timestamp represents preceding complete hour; same convention as severity pipeline.
        rain=h["precipitation"][i]
        strata[k].append(dict(stratum=str(k),grid=str(g),count=cs[t],ksi_count=ks[t],utc_hour=t.isoformat(),rain1=float(rain),rain3=float(sum(h["precipitation"][i-2:i+1])),rain6=float(sum(h["precipitation"][i-5:i+1])),rain24=float(sum(h["precipitation"][i-23:i+1])),temp5=temp/5,anomaly5=(temp-ref["temperature_2m"]["mean"])/5,wind5=wind/5,hot=int(temp>ref["temperature_2m"]["p95"]),cold=int(temp<ref["temperature_2m"]["p05"]),wet=int(rain>=.1-1e-9),wind_ext=int(wind>ref["wind_speed_10m"]["p95"])))
    assert sum(r["count"] for a in strata.values() for r in a)==counts[g]
    case_total+=counts[g]
    for a in strata.values():
        if sum(r["count"] for r in a)>0:
            assert len(a)>=3
            rows.extend(a)
    sources.append({"grid":g,"url":u,"sha256":hashlib.sha256(raw).hexdigest(),"collisions":counts[g]})
    if not cached:time.sleep(3)
d=pd.DataFrame(rows)
assert d["count"].sum()==case_total==12259
assert (d.ksi_count<=d["count"]).all()
assert d.ksi_count.sum()==sum(e["any_ksi"] for e in events if e["year"]==2022 and tuple(e["grid"]) in grids)
assert not d.duplicated(["grid","utc_hour"]).any()
assert (d.rain24>=d.rain6-1e-8).all() and (d.rain6>=d.rain3-1e-8).all() and (d.rain3>=d.rain1-1e-8).all()
for n in (1,3,6,24):
    d[f"wet{n}"]=(d[f"rain{n}"]>=.1-1e-9).astype(int)
    d[f"lograin{n}"]=np.log1p(d[f"rain{n}"])
d.to_csv("occurrence_o2_extended_panel.csv.gz",index=False,compression="gzip")
original=d.copy()
outcomes={"all":int(d["count"].sum()),"ksi_collision":int(d.ksi_count.sum())}
out={"year":2022,"grids":grids,"collisions":case_total,"matched_hours":len(d),"strata":d.stratum.nunique(),"sources":sources,"models":{},"note":"Engineering pilot on fifty highest collision count grids; conditional Poisson frequency ratio, not per-walking-trip risk. Model-based and grid-cluster sandwich standard errors; selected high-count grids, not nationally representative."}
# A positive-total stratum remains informative even if its observed counts are constant.
# statsmodels ConditionalPoisson drops such groups; retain all for the primary fit.
out["constant_count_strata"]=int((d.groupby("stratum")["count"].nunique()==1).sum())
out["constant_count_hours"]=int(d.groupby("stratum")["count"].transform("nunique").eq(1).sum())
out["constant_count_collisions"]=int(d.loc[d.groupby("stratum")["count"].transform("nunique").eq(1),"count"].sum())
out["note"]="All positive-total strata retained in exact conditional multinomial likelihood; grid-cluster sandwich inference, exploratory high-count grids."
out["validation"]={}
out["outcome_counts"]=outcomes
out["sample_by_model"]={}
out["note"]="Exploratory 2022 50-grid occurrence extensions. KSI collision means at least one recorded KSI pedestrian casualty. Lag windows are cumulative preceding complete hours, not independent lag effects. Holm within model and across four wet-window tests separately per outcome."
specs=[]
for outcome in ("all","ksi_collision"):
    for n in (1,3,6,24):
        specs.append((outcome,f"wet{n}",["temp5","hot","cold","wind5","wind_ext",f"wet{n}"]))
    specs.append((outcome,"rain_intensity",["temp5","hot","cold","wind5","wind_ext","wet1","lograin1"]))
for outcome,model,cols in specs:
    name=outcome+":"+model
    d=original.copy()
    if outcome=="ksi_collision":d["count"]=d.ksi_count
    d=d[d.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
    out["sample_by_model"][name]={"collisions":int(d["count"].sum()),"hours":len(d),"strata":int(d.stratum.nunique()),"grids":int(d.grid.nunique())}

    def fit_all(sub):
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
    # Numerical verification against statsmodels on exactly its retained sample.
    keep=d.groupby("stratum")["count"].transform("nunique")>1
    ds=d[keep].reset_index(drop=True)
    m=ConditionalPoisson(ds["count"],ds[cols],groups=ds.stratum).fit(disp=False,maxiter=300)
    bb,_,_,_,_=fit_all(ds)
    diff=float(np.max(np.abs(bb-np.asarray(m.params))))
    assert diff<0.005,("reference fit discrepancy",diff)
    beta,bread,cov,G,grad=fit_all(d)
    out["validation"][name]={"max_abs_beta_difference_on_reference_sample":diff,"normalized_score_max":grad,"reference_n":len(ds),"primary_n":len(d),"grids":G}
    for dest,mat,q,dist in [("models",bread,norm.ppf(.975),norm),("cluster_robust",cov,student_t.ppf(.975,G-1),student_t(G-1))]:
        se=np.sqrt(np.diag(mat))
        terms={k:{"IRR":float(np.exp(beta[i])),"lo":float(np.exp(beta[i]-q*se[i])),"hi":float(np.exp(beta[i]+q*se[i])),"p":float(2*dist.sf(abs(beta[i]/se[i])))} for i,k in enumerate(cols)}
        for k,p in zip(cols,multipletests([terms[k]["p"] for k in cols],method="holm")[1]):terms[k]["holm_p"]=float(p)
        out.setdefault(dest,{})[name]=terms
for dest in ("models","cluster_robust"):
    for outcome in ("all","ksi_collision"):
        keys=[f"wet{n}" for n in (1,3,6,24)]
        terms=[out[dest][outcome+":"+k][k] for k in keys]
        for v,p in zip(terms,multipletests([v["p"] for v in terms],method="holm")[1]):v["holm_across_windows_p"]=float(p)
Path("occurrence_o2_extended.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
