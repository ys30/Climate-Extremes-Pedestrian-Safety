from pathlib import Path
import urllib.request,urllib.parse,json,hashlib,time,math
import pandas as pd
import numpy as np
P=Path("ea_pilot");P.mkdir(exist_ok=True)
BASE="https://environment.data.gov.uk/hydrology"
log=[]
def fetch(path,params):
    u=BASE+path+"?"+urllib.parse.urlencode(params)
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Academic rainfall linkage pilot/1.0"}),timeout=90) as r:
                raw=r.read()
            z=json.loads(raw)
            log.append(dict(url=u,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),rows=len(z["items"]),meta=z.get("meta")))
            return z["items"]
        except Exception as e:
            if i==2:raise
            time.sleep(3*(i+1))
def tail(x):
    if isinstance(x,dict):x=x.get("@id",x.get("label",""))
    return str(x).rsplit("/",1)[-1]
stations=fetch("/id/open/stations.json",{"observedProperty":"rainfall","from":"2024-01-01","to":"2024-12-31","_limit":10000})
assert isinstance(stations,list) and 0<len(stations)<10000
measures=fetch("/id/measures.json",{"observedProperty":"rainfall","observationType":"Qualified","periodName":"15min","_limit":10000})
assert isinstance(measures,list) and 0<len(measures)<10000
(P/"station_catalogue.json").write_text(json.dumps(stations,indent=2))
(P/"measure_catalogue.json").write_text(json.dumps(measures,indent=2))
rows=[]
for m in measures:
    if float(m.get("period",0))!=900 or m.get("unitName")!="mm" or m.get("parameterName","").lower()!="rainfall":continue
    if "qualified" not in str(m.get("observationType","")).lower():continue
    rows.append(dict(station=tail(m.get("station","")),measure=tail(m["@id"])))
assert rows,"No explicitly qualified 900-second mm rainfall measures"
g=pd.read_csv("coast/revision_coastal_grid_audit.csv")
s=pd.DataFrame([dict(station=tail(a["@id"]),label=a.get("label"),lat=a.get("lat"),lon=a.get("long")) for a in stations]).dropna(subset=["lat","lon"])
s=s.merge(pd.DataFrame(rows),on="station").sort_values(["station","measure"]).drop_duplicates("station")
def dist(lat,lon):
    p=np.radians(s.lat-lat);q=np.radians(s.lon-lon)
    a=np.sin(p/2)**2+np.cos(np.radians(lat))*np.cos(np.radians(s.lat))*np.sin(q/2)**2
    return 6371*2*np.arcsin(np.sqrt(np.clip(a,0,1)))
c=[]
for _,x in g.iterrows():
    d=dist(x.latitude,x.longitude);i=d.idxmin()
    if d.loc[i]<=20:c.append(dict(grid=x.grid,latitude=x.latitude,longitude=x.longitude,station=s.loc[i,"station"],measure=s.loc[i,"measure"],distance_km=float(d.loc[i])))
c=pd.DataFrame(c);assert len(c)>0
c.to_csv(P/"nearest_candidates.csv",index=False)
# Geographic stratification only; no selection by weather associations or outcome counts.
c["band"]=c.latitude.astype(int)
pilot=c.sort_values(["distance_km","station"]).drop_duplicates("station").groupby("band").head(2).head(12)
audit=[];flags=[];hourly=[]
for _,x in pilot.iterrows():
    try:
        a=fetch("/id/measures/"+urllib.parse.quote(x.measure,safe="")+"/readings.json",{"mineq-date":"2024-01-01","maxeq-date":"2025-01-01","_limit":40000,"_view":"full"})
        d=pd.DataFrame(a)
        assert 0<len(d)<40000
        assert {"dateTime","value","quality","completeness"}.issubset(d.columns),list(d.columns)
        d["value"]=pd.to_numeric(d.value,errors="coerce")
        d["utc"]=pd.to_datetime(d.dateTime,utc=True,errors="coerce")
        for k in ["quality","completeness","qcode"]:
            if k not in d:d[k]="(absent)"
        for (quality,complete,qcode),b in d.groupby(["quality","completeness","qcode"],dropna=False):
            flags.append(dict(station=x.station,quality=quality,completeness=complete,qcode=qcode,n=len(b),positive=int(b.value.gt(0).sum())))
        # Conservative pilot: require explicit Good and Complete, no flagged snow/trace/apportionment.
        valid=d.quality.eq("Good") & d.completeness.eq("Complete") & d.value.ge(0) & np.isfinite(d.value) & d.utc.notna() & d.utc.dt.minute.mod(15).eq(0) & d.utc.dt.second.eq(0) & ~d.qcode.fillna("").astype(str).str.contains("Snow|Trace|Apportioned|Rastered",case=False)
        q=d[valid].copy()
        q=q[~q.utc.duplicated(keep=False)]
        # Candidate end-labelled aggregation; interval convention must be independently established before inference.
        q["hour_end"]=q.utc.dt.ceil("h")
        h=q.groupby("hour_end").value.agg(["sum","size"])
        h=h[h["size"].eq(4)]
        h=h[(h.index>pd.Timestamp("2024-01-01",tz="UTC"))&(h.index<=pd.Timestamp("2025-01-01",tz="UTC"))]
        for t,v in h["sum"].items():hourly.append(dict(station=x.station,hour_end=t.isoformat(),mm=v))
        audit.append(dict(station=x.station,measure=x.measure,status="read",records=len(d),good_complete_quarters=len(q),complete_hours=len(h),coverage=len(h)/8784,positive_hours=int(h["sum"].gt(0).sum()),max_mm=h["sum"].max()))
    except Exception as e:
        audit.append(dict(station=x.station,measure=x.measure,status="failed",error=repr(e)))
    time.sleep(1)
pd.DataFrame(audit).to_csv(P/"pilot_audit.csv",index=False)
pd.DataFrame(flags).to_csv(P/"quality_flags.csv",index=False)
pd.DataFrame(hourly).to_csv(P/"candidate_hourly.csv",index=False)
(P/"request_manifest.json").write_text(json.dumps(log,indent=2))
print("CATALOGUE",len(stations),len(measures),"matched grids",len(c),"pilot stations",len(pilot))
print(pd.DataFrame(audit).to_string(index=False))
print("Pilot only; timestamps and flags must be resolved before regression. No missing data coded zero.")
