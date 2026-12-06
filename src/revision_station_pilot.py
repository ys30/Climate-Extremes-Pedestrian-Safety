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
pilot=stations.groupby("band",sort=True).head(3)
audit=[]
for _,s in pilot.iterrows():
    for year in [2021,2024]:
        u=f"{BASE}/{year}/{s.id}.csv"
        b=fetch(u)
        rec=dict(station=s.id,year=year,lat=float(s.LAT),lon=float(s.LON),nearest_grid_km=float(s.distance),url=u)
        if b is None:
            audit.append(dict(rec,status="not_found"));continue
        try:
            q=pd.read_csv(io.BytesIO(b),dtype=str,low_memory=False)
            if not {"STATION","DATE"}.issubset(q.columns):raise ValueError("missing station/date columns")
            if q.empty or not q.STATION.str.zfill(11).eq(s.id).all():raise ValueError("empty or mismatched station")
        except (pd.errors.ParserError,UnicodeError,ValueError) as e:
            audit.append(dict(rec,status="invalid_response",error=str(e),sha256=hashlib.sha256(b).hexdigest(),prefix=b[:160].decode("utf-8",errors="replace")))
            continue
        aa=[c for c in ["AA1","AA2","AA3","AA4"] if c in q]
        counts={};quality={};conditions={};minutes={};valid_hours=set()
        for c in aa:
            for ts,value in zip(q.DATE,q[c]):
                if pd.isna(value):continue
                z=value.split(",")
                if len(z)!=4:continue
                duration,depth,condition,qc=z
                counts[duration]=counts.get(duration,0)+1
                if duration!="01":continue
                quality[qc]=quality.get(qc,0)+1
                conditions[condition]=conditions.get(condition,0)+1
                t=pd.Timestamp(ts)
                minute=str(t.minute)
                minutes[minute]=minutes.get(minute,0)+1
                # Conservative candidate only: explicit one-hour accumulation,
                # exact UTC hour, no missing depth, accepted quality and ordinary condition.
                if t.minute==0 and t.second==0 and depth.isdigit() and depth!="9999" and qc in ("1","5") and condition=="9":
                    valid_hours.add(t.isoformat())
        audit.append(dict(rec,status="ok",sha256=hashlib.sha256(b).hexdigest(),rows=len(q),duration_counts=counts,one_hour_quality=quality,one_hour_conditions=conditions,one_hour_end_minutes=minutes,conservative_candidate_hours=len(valid_hours)))
        time.sleep(1)
Path("station_pilot.json").write_text(json.dumps({"catalog_sha256":hashlib.sha256(raw).hexdigest(),"eligible_stations":len(stations),"pilot_stations":len(pilot),"records":audit,"note":"Availability audit only. Candidate QC/condition interpretation must be verified against NOAA format documentation before inference; missing observations are never treated as zero."},indent=2))
print(json.dumps(audit,indent=2))
assert any(x["status"]=="ok" for x in audit),"No validated station CSV files"
