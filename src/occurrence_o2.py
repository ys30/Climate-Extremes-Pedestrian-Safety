import json,hashlib,urllib.request,urllib.error,time
from pathlib import Path
from datetime import datetime,timedelta,timezone
from zoneinfo import ZoneInfo
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
from statsmodels.discrete.conditional_models import ConditionalPoisson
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
    cs=Counter(datetime.fromisoformat(e["utc_hour"]) for e in events if e["year"]==2022 and tuple(e["grid"])==g)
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
        strata[k].append(dict(stratum=str(k),grid=str(g),count=cs[t],temp5=temp/5,anomaly5=(temp-ref["temperature_2m"]["mean"])/5,wind5=wind/5,hot=int(temp>ref["temperature_2m"]["p95"]),cold=int(temp<ref["temperature_2m"]["p05"]),wet=int(rain>=.1-1e-9),wind_ext=int(wind>ref["wind_speed_10m"]["p95"])))
    assert sum(r["count"] for a in strata.values() for r in a)==counts[g]
    case_total+=counts[g]
    for a in strata.values():
        if sum(r["count"] for r in a)>0:
            assert len(a)>=3
            rows.extend(a)
    sources.append({"grid":g,"url":u,"sha256":hashlib.sha256(raw).hexdigest(),"collisions":counts[g]})
    if not cached:time.sleep(3)
d=pd.DataFrame(rows)
assert d["count"].sum()==case_total
out={"year":2022,"grids":grids,"collisions":case_total,"matched_hours":len(d),"strata":d.stratum.nunique(),"sources":sources,"models":{},"note":"Engineering pilot on fifty highest collision count grids; conditional Poisson frequency ratio, not per-walking-trip risk. Model-based and grid-cluster sandwich standard errors; selected high-count grids, not nationally representative."}
for name,cols in [("absolute",["temp5","wind5","wet"]),("anomaly",["anomaly5","wind5","wet"]),("extremes",["temp5","hot","cold","wind5","wind_ext","wet"])]:
    m=ConditionalPoisson(d["count"],d[cols],groups=d.stratum).fit(disp=False,maxiter=200)
    ci=m.conf_int()
    # Conditional score per stratum: observed counts minus conditional multinomial expectations.
    x=d[cols].to_numpy(dtype=float); y=d["count"].to_numpy(dtype=float)
    beta=np.asarray(m.params); eta=x@beta
    scores=[]; info=np.zeros((len(cols),len(cols)))
    for _,idx in d.groupby("stratum").indices.items():
        xx=x[idx]; yy=y[idx]; z=eta[idx]; p=np.exp(z-z.max());p/=p.sum()
        mu=p@xx; centered=xx-mu; total=yy.sum()
        info+=total*(centered.T*p)@centered
        scores.append((d.iloc[idx[0]].grid, (yy-total*p)@xx))
    bygrid=defaultdict(lambda:np.zeros(len(cols)))
    for g,score in scores:bygrid[g]+=score
    G=len(bygrid); assert G==50
    bread=np.linalg.inv(info)
    meat=sum(np.outer(v,v) for v in bygrid.values())
    cov=(G/(G-1))*bread@meat@bread
    se=np.sqrt(np.diag(cov))
    from scipy.stats import t as student_t
    q=student_t.ppf(.975,G-1)
    out.setdefault("cluster_robust",{})[name]={k:{"IRR":float(np.exp(beta[i])),"lo":float(np.exp(beta[i]-q*se[i])),"hi":float(np.exp(beta[i]+q*se[i])),"p":float(2*student_t.sf(abs(beta[i]/se[i]),G-1))} for i,k in enumerate(cols)}

    assert np.isfinite(m.params).all() and np.isfinite(ci).all().all()
    out["models"][name]={k:{"IRR":float(np.exp(m.params[k])),"lo":float(np.exp(ci.loc[k,0])),"hi":float(np.exp(ci.loc[k,1])),"p":float(m.pvalues[k])} for k in cols}
Path("occurrence_o2.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
