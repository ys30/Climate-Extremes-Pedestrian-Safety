import argparse,json,hashlib,urllib.request,urllib.error,time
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
p=argparse.ArgumentParser()
p.add_argument("--year",type=int,choices=[2021,2022,2023,2024,2025],required=True)
p.add_argument("--batch",type=int,choices=range(10),required=True)
args=p.parse_args()
year=args.year
batch=args.batch
zone=ZoneInfo("Europe/London")
events=json.loads(Path("occurrence_events.json").read_text())
assert len(events)==82037
b=json.loads(Path("climate_c5.json").read_text())
lookup={(tuple(g["grid"]),s["month"],s["utc_hour"]):s for g in b["grids"] for s in g["statistics"]}
counts=Counter(tuple(e["grid"]) for e in events if e["year"]==year)
all_grids=sorted(tuple(g["grid"]) for g in b["grids"])
assert len(all_grids)==200
assert sum(counts[g] for g in all_grids)=={2021:14450,2022:17011,2023:16705,2024:16657,2025:17214}[year]
grids=all_grids[batch*20:(batch+1)*20]
assert len(grids)==20
selected_events=defaultdict(list)
for e in events:
    if e["year"]==year and tuple(e["grid"]) in grids:selected_events[tuple(e["grid"])].append(e)
rows=[];sources=[];case_total=0
for g in grids:
    u=url(params(*g,f"{year-1}-12-31",f"{year+1}-01-01"))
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
    h=data["hourly"];start=datetime(year-1,12,31,tzinfo=timezone.utc)
    expected=[start+timedelta(hours=i) for i in range(int((datetime(year+1,1,2,tzinfo=timezone.utc)-start).total_seconds()/3600))]
    assert h["time"]==[t.replace(tzinfo=None).isoformat(timespec="minutes") for t in expected]
    for v in VARIABLES:
        assert data["hourly_units"][v]==UNITS[v] and len(h[v])==len(expected) and np.isfinite(h[v]).all()
        if v!="temperature_2m":assert min(h[v])>=0
    if not cached:
        tmp=path.with_suffix(".tmp");tmp.write_bytes(raw);tmp.replace(path)
    print(json.dumps({"grid":g,"stage":"validated","hours":len(expected)}),flush=True)
    selected=selected_events[g]
    cs=Counter(datetime.fromisoformat(e["utc_hour"]) for e in selected)
    ks=Counter(datetime.fromisoformat(e["utc_hour"]) for e in selected if e["any_ksi"]==1)
    strata=defaultdict(list)
    for i,t in enumerate(expected):
        local=t.astimezone(zone)
        if local.year!=year:continue
        naive=local.replace(tzinfo=None)
        candidates={naive.replace(tzinfo=zone,fold=k).astimezone(timezone.utc) for k in (0,1)}
        candidates={x for x in candidates if x.astimezone(zone).replace(tzinfo=None)==naive}
        if len(candidates)!=1:
            assert cs[t]==0
            continue
        k=(year,g,local.month,local.weekday(),local.hour)
        ref=lookup[(g,t.month,t.hour)]
        temp=h["temperature_2m"][i];wind=h["wind_speed_10m"][i]
        # Hourly precipitation timestamp represents preceding complete hour; same convention as severity pipeline.
        rain=h["precipitation"][i]
        strata[k].append(dict(stratum=str(k),grid=str(g),year=year,count=cs[t],ksi_count=ks[t],utc_hour=t.isoformat(),rain_same=float(h["precipitation"][i+1]),rain_future=float(h["precipitation"][i+2]),rain1=float(rain),rain3=float(sum(h["precipitation"][i-2:i+1])),rain6=float(sum(h["precipitation"][i-5:i+1])),rain24=float(sum(h["precipitation"][i-23:i+1])),temp5=temp/5,anomaly5=(temp-ref["temperature_2m"]["mean"])/5,wind5=wind/5,hot=int(temp>ref["temperature_2m"]["p95"]),cold=int(temp<ref["temperature_2m"]["p05"]),wet=int(rain>=.1-1e-9),wind_ext=int(wind>ref["wind_speed_10m"]["p95"])))
    assert sum(r["count"] for a in strata.values() for r in a)==counts[g]
    case_total+=counts[g]
    for a in strata.values():
        if sum(r["count"] for r in a)>0:
            assert len(a)>=3
            rows.extend(a)
    sources.append({"grid":g,"url":u,"sha256":hashlib.sha256(raw).hexdigest(),"collisions":counts[g]})
    if not cached:time.sleep(3)
d=pd.DataFrame(rows)
assert d["count"].sum()==case_total==sum(counts[g] for g in grids)
assert (d.ksi_count<=d["count"]).all()
assert d.ksi_count.sum()==sum(e["any_ksi"] for e in events if e["year"]==year and tuple(e["grid"]) in grids)
assert not d.duplicated(["grid","utc_hour"]).any()
assert (d.rain24>=d.rain6-1e-8).all() and (d.rain6>=d.rain3-1e-8).all() and (d.rain3>=d.rain1-1e-8).all()
for n in (1,3,6,24):
    d[f"wet{n}"]=(d[f"rain{n}"]>=.1-1e-9).astype(int)
    d[f"lograin{n}"]=np.log1p(d[f"rain{n}"])
stem=f"revision_timing_{year}_{batch:02d}"
d.to_csv(stem+".csv.gz",index=False,compression="gzip")
manifest={"year":year,"batch":batch,"grids":grids,"sources":sources,"collisions":int(d["count"].sum()),"ksi_collisions":int(d.ksi_count.sum()),"hours":len(d),"strata":int(d.stratum.nunique()),"panel_sha256":hashlib.sha256(Path(stem+".csv.gz").read_bytes()).hexdigest()}
Path(stem+".json").write_text(json.dumps(manifest,indent=2,allow_nan=False))
print(json.dumps({k:v for k,v in manifest.items() if k!="sources"},indent=2,allow_nan=False))
