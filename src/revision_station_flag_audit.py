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
    vals={}; flags={}; examples={}
    for c in ["AA1","AA2","AA3","AA4"]:
        if c not in q:continue
        for ts,v in zip(q.DATE,q[c]):
            if pd.isna(v):continue
            z=v.split(",")
            if len(z)!=4:continue
            duration,depth,condition,qc=z
            if duration!="01":continue
            key=f"{condition}:{qc}"
            f=flags.setdefault(key,{"missing":0,"zero":0,"positive":0})
            kind="missing" if not depth.isdigit() or depth=="9999" else "zero" if int(depth)==0 else "positive"
            f[kind]+=1
            ex=examples.setdefault(key,[])
            if len(ex)<5:ex.append({"time":ts,"raw":v,"report_type":str(q.loc[q.DATE==ts,"REPORT_TYPE"].iloc[0]) if "REPORT_TYPE" in q else None})
            if not depth.isdigit() or depth=="9999" or condition!="9" or qc not in ("1","5"):continue
            t=pd.Timestamp(ts,tz="UTC") if pd.Timestamp(ts).tzinfo is None else pd.Timestamp(ts).tz_convert("UTC")
            if t!=t.floor("h"):continue
            vals.setdefault(t,set()).add(int(depth)/10)
    good={t:next(iter(v)) for t,v in vals.items() if len(v)==1}
    audit.append(dict(rec,status="ok",sha256=hashlib.sha256(b).hexdigest(),hours=len(good),conflicting_hours=len(vals)-len(good),wet_hours=sum(v>=.1 for v in good.values()),flag_depth_counts=flags,flag_examples=examples))
    if len(good)>=.70*8784:
        records.extend(dict(station=s.id,utc_end=t,station_mm=v) for t,v in good.items())
    time.sleep(1)
Path("station_flag_audit_2024.json").write_text(json.dumps(audit,indent=2))
print(json.dumps([{"station":x["station"],"flags":x.get("flag_depth_counts",{})} for x in audit],indent=2))
from collections import Counter
total=Counter()
for x in audit:
    for flag,counts in x.get("flag_depth_counts",{}).items():
        for kind,n in counts.items():total[(flag,kind)]+=n
print(json.dumps({f"{flag}:{kind}":n for (flag,kind),n in sorted(total.items())},indent=2))
