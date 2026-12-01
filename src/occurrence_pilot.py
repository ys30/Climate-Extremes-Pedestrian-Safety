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
grids=sorted(counts,key=lambda g:(-counts[g],g))[:10]
assert len(grids)==10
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
        strata[k].append(dict(stratum=str(k),count=cs[t],temp5=temp/5,anomaly5=(temp-ref["temperature_2m"]["mean"])/5,wind5=wind/5,hot=int(temp>ref["temperature_2m"]["p95"]),cold=int(temp<ref["temperature_2m"]["p05"]),wet=int(rain>=.1-1e-9),wind_ext=int(wind>ref["wind_speed_10m"]["p95"])))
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
out={"year":2022,"grids":grids,"collisions":case_total,"matched_hours":len(d),"strata":d.stratum.nunique(),"sources":sources,"models":{},"note":"Engineering pilot on ten highest collision count grids; conditional Poisson frequency ratio, not per-walking-trip risk. Model-based standard errors only, not final spatially robust inference."}
for name,cols in [("absolute",["temp5","wind5","wet"]),("anomaly",["anomaly5","wind5","wet"]),("extremes",["temp5","hot","cold","wind5","wind_ext","wet"])]:
    m=ConditionalPoisson(d["count"],d[cols],groups=d.stratum).fit(disp=False,maxiter=200)
    ci=m.conf_int()
    assert np.isfinite(m.params).all() and np.isfinite(ci).all().all()
    out["models"][name]={k:{"IRR":float(np.exp(m.params[k])),"lo":float(np.exp(ci.loc[k,0])),"hi":float(np.exp(ci.loc[k,1])),"p":float(m.pvalues[k])} for k in cols}
Path("occurrence_pilot.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
