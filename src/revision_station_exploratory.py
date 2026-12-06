import csv,io,json,time,hashlib,urllib.request,urllib.error
from pathlib import Path
import numpy as np
import pandas as pd
BASE="https://noaa-global-hourly-pds.s3.amazonaws.com"
def fetch(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(url,timeout=90) as f:return f.read()
        except urllib.error.HTTPError as e:
            if e.code==404:return None
            if e.code!=429 and e.code<500:raise
            if i==3:raise
            delay=e.headers.get("Retry-After","")
            time.sleep(max(30*2**i,int(delay) if delay.isdigit() else 0))
        except (OSError,TimeoutError):
            if i==3:raise
            time.sleep(30*2**i)
d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
import ast
grids=np.array(sorted({ast.literal_eval(g) for g in d.grid}))
def dist(lat,lon):
    a=np.radians(grids[:,0]-lat);b=np.radians(grids[:,1]-lon)
    h=np.sin(a/2)**2+np.cos(np.radians(lat))*np.cos(np.radians(grids[:,0]))*np.sin(b/2)**2
    return 6371*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
url="https://www.ncei.noaa.gov/pub/data/noaa/isd-history.csv"
raw=fetch(url)
assert raw is not None
stations=pd.read_csv(io.BytesIO(raw),dtype={"USAF":str,"WBAN":str})
stations=stations[(stations.CTRY=="UK") & (stations.END>=20210101) & (stations.BEGIN<=20241231)].dropna(subset=["LAT","LON"]).copy()
stations["id"]=stations.USAF.str.zfill(6)+stations.WBAN.str.zfill(5)
stations=stations[stations.id.str.fullmatch(r"\d{11}",na=False)]
stations["distance"]=stations.apply(lambda x:float(dist(x.LAT,x.LON).min()),axis=1)
stations=stations[stations.distance<=30].sort_values(["distance","id"]).drop_duplicates("id")
# Outcome-blind geographic pilot: choose nearest stations across latitude bands.
stations["band"]=np.floor(stations.LAT).astype(int)
pilot=stations

# Strict QC: condition 9 is missing condition metadata, not missing depth.
# Trace/accumulation flags excluded; only explicit numeric one-hour amounts.
records=[]; audit=[]
for _,s in pilot.iterrows():
    u=f"{BASE}/2024/{s.id}.csv"
    b=fetch(u)
    rec=dict(station=s.id,lat=float(s.LAT),lon=float(s.LON),url=u)
    if b is None:
        audit.append(dict(rec,status="not_found"));continue
    try:
        q=pd.read_csv(io.BytesIO(b),dtype=str,low_memory=False)
        assert {"STATION","DATE"}.issubset(q.columns) and q.STATION.str.zfill(11).eq(s.id).all()
    except (pd.errors.ParserError,UnicodeError,AssertionError) as e:
        audit.append(dict(rec,status="invalid_response",error=str(e)));continue
    vals={}
    for c in ["AA1","AA2","AA3","AA4"]:
        if c not in q:continue
        for ts,v in zip(q.DATE,q[c]):
            if pd.isna(v):continue
            z=v.split(",")
            if len(z)!=4:continue
            duration,depth,condition,qc=z
            if duration!="01" or not depth.isdigit() or depth=="9999" or condition not in ("3","9") or qc not in ("1","5"):continue
            t=pd.Timestamp(ts,tz="UTC") if pd.Timestamp(ts).tzinfo is None else pd.Timestamp(ts).tz_convert("UTC")
            if t!=t.floor("h"):continue
            vals.setdefault(t,set()).add(int(depth)/10)
    good={t:next(iter(v)) for t,v in vals.items() if len(v)==1}
    audit.append(dict(rec,status="ok",sha256=hashlib.sha256(b).hexdigest(),hours=len(good),conflicting_hours=len(vals)-len(good),wet_hours=sum(v>=.1 for v in good.values())))
    if len(good)>=.70*8784:
        records.extend(dict(station=s.id,utc_end=t,station_mm=v) for t,v in good.items())
    time.sleep(1)
Path("station_exploratory_coverage.json").write_text(json.dumps(audit,indent=2))
obs=pd.DataFrame(records)
assert not obs.empty,"No station passed coverage gate"
assert obs.station_mm.gt(0).any() and obs.station_mm.eq(0).any()
assert not obs.duplicated(["station","utc_end"]).any()
obs.to_csv("station_exploratory_hourly.csv.gz",index=False,compression="gzip")
eligible={x["station"] for x in audit if x.get("hours",0)>=.70*8784}
q=d[d.year==2024].copy()
q["utc_end"]=pd.to_datetime(q.utc_hour,utc=True)+pd.Timedelta(hours=1)
mapping=[]
for g in sorted(q.grid.unique()):
    lat,lon=ast.literal_eval(g)
    cand=[]
    for _,s in stations[stations.id.isin(eligible)].iterrows():
        a=np.radians(s.LAT-lat);b=np.radians(s.LON-lon)
        h=np.sin(a/2)**2+np.cos(np.radians(lat))*np.cos(np.radians(s.LAT))*np.sin(b/2)**2
        km=6371*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
        if km<=30:cand.append((float(km),s.id))
    if cand:
        km,st=min(cand);mapping.append(dict(grid=g,station=st,distance_km=km))
q=q.merge(pd.DataFrame(mapping),on="grid",how="inner",validate="many_to_one")
q=q.merge(obs,on=["station","utc_end"],how="left",validate="many_to_one")
q.to_csv("station_exploratory_matched.csv.gz",index=False,compression="gzip")
out=[]
# Exploratory only: condition 3 contradicts documented meaning; test offsets on common complete rows.
for delta in [-2,-1,0,1,2]:
    shifted=obs.copy();shifted["utc_end"]=shifted.utc_end+pd.Timedelta(hours=delta)
    q=q.merge(shifted.rename(columns={"station_mm":f"mm_shift_{delta}"}),on=["station","utc_end"],how="left",validate="many_to_one")
for km in [10,20,30]:
    z=q[q.distance_km<=km];v=z.dropna(subset=["station_mm"])
    if v.empty:continue
    x=v.rain_same;y=v.station_mm
    if y.nunique()<2 or x.nunique()<2:raise ValueError("constant precipitation")
    common=z.dropna(subset=[f"mm_shift_{i}" for i in [-2,-1,0,1,2]])
    offsets=[dict(shift=i,n=len(common),pearson=float(common.rain_same.corr(common[f"mm_shift_{i}"]))) for i in [-2,-1,0,1,2]]
    out.append(dict(offset_diagnostics=offsets,distance_km=km,grids=int(v.grid.nunique()),stations=int(v.station.nunique()),eligible_hours=len(z),paired_hours=len(v),paired_events=int(v["count"].sum()),coverage=len(v)/len(z),pearson=x.corr(y),spearman=x.corr(y,method="spearman"),MAE=float(abs(x-y).mean()),RMSE=float(np.sqrt(((x-y)**2).mean())),wet_agreement=float(((x>=.1-1e-9)==(y>=.1)).mean()),wet_table=pd.crosstab(x>=.1-1e-9,y>=.1).to_dict()))
Path("station_exploratory_agreement.json").write_text(json.dumps(out,indent=2,default=str,allow_nan=False))
print(json.dumps(out,indent=2,default=str))
