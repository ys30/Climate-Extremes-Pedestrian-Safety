import json,hashlib
from pathlib import Path
from datetime import datetime,timezone
from zoneinfo import ZoneInfo
import pandas as pd
from audit import Links,get,CATALOG,source,read,key
P=Path("v172_link");P.mkdir(exist_ok=True)
events=json.loads(Path("occurrence_events.json").read_text())
old=json.loads(Path("occurrence_audit.json").read_text())
assert len(events)==82037
p=Path("revision_timing_full.csv.gz")
manifest=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(p.read_bytes()).hexdigest()==manifest["panel_sha256"]
d=pd.read_csv(p)
zone=ZoneInfo("Europe/London")
parser=Links();parser.feed(get(CATALOG).decode("utf-8"))
rows=[];sources=[]
for y in range(2021,2026):
    raw,meta=read(source(parser.urls,y,"collision"))
    lookup={key(r):r for r in raw};assert len(lookup)==len(raw)
    assert all(k in meta["columns"] for k in ["date","time","weather_conditions","road_surface_conditions"])
    previous=old[str(y)]["source_collision"]
    sources.append(dict(year=y,current=meta,previous_sha256=previous["sha256"],identical_bytes=meta["sha256"]==previous["sha256"]))
    for e in events:
        if e["year"]!=y:continue
        a=lookup[e["collision"]]
        try:day=datetime.strptime(a["date"],"%d/%m/%Y")
        except ValueError:day=datetime.strptime(a["date"],"%Y-%m-%d")
        naive=datetime.combine(day,datetime.strptime(a["time"],"%H:%M").time())
        ts={naive.replace(tzinfo=zone,fold=i).astimezone(timezone.utc) for i in (0,1)}
        ts={t for t in ts if t.astimezone(zone).replace(tzinfo=None)==naive}
        assert len(ts)==1
        t=ts.pop()
        assert t.replace(minute=0,second=0,microsecond=0).isoformat()==e["utc_hour"]
        assert naive.month==e["local_month"] and naive.weekday()==e["local_weekday"] and naive.hour==e["local_hour"]
        rows.append(dict(year=y,grid=str(tuple(e["grid"])),utc_hour=e["utc_hour"],minute=t.minute,any_ksi=e["any_ksi"],weather=a["weather_conditions"],surface=a["road_surface_conditions"],speed_limit=a.get("speed_limit","")))
q=pd.DataFrame(rows);assert len(q)==82037
k=["grid","utc_hour"]
agg=q.groupby(k).agg(count=("minute","size"),ksi_count=("any_ksi","sum")).reset_index()
z=d.merge(agg,on=k,how="outer",suffixes=("_frozen","_linked"),indicator=True,validate="one_to_one")
assert not z._merge.eq("right_only").any()
for col in ["count","ksi_count"]:assert z[col+"_frozen"].eq(z[col+"_linked"].fillna(0)).all()
q=q.merge(d[k+["stratum","rain_same","rain1","rain_future"]],on=k,validate="many_to_one")
q.to_csv(P/"linked_events.csv.gz",index=False,compression="gzip")
q.groupby(["year","minute"]).size().rename("collisions").reset_index().to_csv(P/"minute_distribution.csv",index=False)
for field in ["weather","surface"]:
    q.groupby(["year",field],dropna=False).size().rename("collisions").reset_index().to_csv(P/(field+"_codes.csv"),index=False)
(P/"manifest.json").write_text(json.dumps(dict(sources=sources,events=len(q),ksi=int(q.any_ksi.sum()),panel_sha256=manifest["panel_sha256"],linked_sha256=hashlib.sha256((P/"linked_events.csv.gz").read_bytes()).hexdigest(),note="No collision IDs in derived linked output. Official source version differences are recorded, not assumed equivalent; exact frozen hourly counts and local date components verified."),indent=2))
print(q.groupby("year").agg(events=("minute","size"),ksi=("any_ksi","sum"),minute_zero=("minute",lambda x:int((x==0).sum())),minute_thirty=("minute",lambda x:int((x==30).sum()))).to_string())
print(q.weather.value_counts(dropna=False).to_string())
print(q.surface.value_counts(dropna=False).to_string())
print("source byte parity",[(s["year"],s["identical_bytes"]) for s in sources])
