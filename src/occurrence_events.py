import json,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
from zoneinfo import ZoneInfo
from audit import Links,get,CATALOG,source,read,audit,key
zone=ZoneInfo("Europe/London")
p=Links();p.feed(get(CATALOG).decode("utf-8"))
b=json.loads(Path("climate_c5.json").read_text())
grids={tuple(g["grid"]) for g in b["grids"]}
out={}; refs=[]
for y in range(2021,2026):
    c,cm=read(source(p.urls,y,"collision"));s,sm=read(source(p.urls,y,"casualty"))
    a=audit(c,s)
    cohort=[r for f in Path("cohorts").glob("cohort_*.json") for r in json.loads(f.read_text()) if int(r.get("year",2022))==y]
    by=defaultdict(list)
    for r in cohort:by[r["collision"]].append(r)
    lookup={key(r):r for r in c}
    ped=defaultdict(list)
    for r in s:
        if r["casualty_type"].strip()=="0":ped[key(r)].append(r)
    assert set(by)<=set(ped)
    counts=Counter()
    for k,rs in by.items():
        arow=lookup[k]
        g={(r["grid_lat"],r["grid_lon"]) for r in rs}
        assert len(g)==1
        if next(iter(g)) not in grids:continue
        try:day=datetime.strptime(arow["date"],"%d/%m/%Y")
        except ValueError:day=datetime.strptime(arow["date"],"%Y-%m-%d")
        naive=datetime.combine(day,datetime.strptime(arow["time"],"%H:%M").time())
        ts={naive.replace(tzinfo=zone,fold=i).astimezone(timezone.utc) for i in (0,1)}
        ts={x for x in ts if x.astimezone(zone).replace(tzinfo=None)==naive}
        assert len(ts)==1
        t=ts.pop().replace(minute=0,second=0,microsecond=0)
        g=next(iter(g));counts[(g,t.isoformat())]+=1
        refs.append({"year":y,"collision":k,"grid":g,"utc_hour":t.isoformat(),"local_month":day.month,"local_weekday":day.weekday(),"local_hour":naive.hour,"pedestrian_casualties":len(rs),"any_ksi":int(any(r["ksi"] for r in rs))})
    covered=[r for r in refs if r["year"]==y]
    assert sum(counts.values())==len(covered)
    out[y]={"all_pedestrian_collisions":len(ped),"matched_collisions":len(by),"c5_collisions":len(covered),"c5_casualties":sum(r["pedestrian_casualties"] for r in covered),"occupied_grid_hours":len(counts),"max_collisions_per_hour":max(counts.values()),"source_collision":cm,"source_casualty":sm}
assert len({(r["year"],r["collision"]) for r in refs})==len(refs)
Path("occurrence_events.json").write_text(json.dumps(refs,separators=(",",":")))
Path("occurrence_audit.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
