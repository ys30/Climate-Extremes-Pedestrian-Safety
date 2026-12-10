from pathlib import Path
import urllib.request,urllib.parse,json,hashlib,time,math
import pandas as pd
import numpy as np
import argparse
p=argparse.ArgumentParser();p.add_argument("--batch",type=int,required=True,choices=range(4));args=p.parse_args()
P=Path("r3_ea_quarters");P.mkdir(exist_ok=True)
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

s=pd.read_csv("agreement/selected_stations.csv").query("radius==20")
assert s.grid.nunique()==94 and s.station.nunique()==88
s=s[["station","measure"]].drop_duplicates().sort_values("station")
assert len(s)==88
s=s.iloc[args.batch::4]
original=pd.read_csv("agreement/matched_panel.csv.gz").query("radius==20")
original=original[["station","utc_hour","gauge_shift_0"]].drop_duplicates()
assert not original.duplicated(["station","utc_hour"]).any()
original["utc_hour"]=pd.to_datetime(original.utc_hour,utc=True)
audit=[];hourly=[];quarters=[]
for _,x in s.iterrows():
    a=fetch("/id/measures/"+urllib.parse.quote(x.measure,safe="")+"/readings.json",{"mineq-date":"2024-01-01","maxeq-date":"2025-01-01","_limit":40000,"_view":"full"})
    d=pd.DataFrame(a);assert 0<len(d)<40000
    assert {"dateTime","value","quality","completeness"}.issubset(d.columns)
    d["value"]=pd.to_numeric(d.value,errors="coerce")
    d["utc"]=pd.to_datetime(d.dateTime,utc=True,errors="coerce")
    if "qcode" not in d:d["qcode"]="(absent)"
    valid=d.quality.eq("Good") & d.completeness.eq("Complete") & d.value.ge(0) & np.isfinite(d.value) & d.utc.notna() & d.utc.dt.minute.mod(15).eq(0) & d.utc.dt.second.eq(0) & ~d.qcode.fillna("").astype(str).str.contains("Snow|Trace|Apportioned|Rastered",case=False)
    q=d[valid].copy();q=q[~q.utc.duplicated(keep=False)]
    # Preserve the original valid quarters, no interpolation or zero fill.
    quarters.append(q[["utc","value"]].assign(station=x.station))
    z={}
    for mode in ["end","start"]:
        # Same recorded values; only interval labelling changes by 15 minutes.
        key=(q.utc-pd.Timedelta(minutes=15)).dt.floor("h") if mode=="end" else q.utc.dt.floor("h")
        h=q.groupby(key).value.agg(["sum","size"])
        h=h[h["size"].eq(4)]
        h=h[(h.index>=pd.Timestamp("2024-01-01",tz="UTC"))&(h.index<pd.Timestamp("2025-01-01",tz="UTC"))]
        z[mode]=h["sum"].rename(mode)
    h=pd.concat(z,axis=1);h.index.name="utc_hour"
    h=h.reset_index().assign(station=x.station)
    old=original[original.station.eq(x.station)]
    paired=old.merge(h,on=["station","utc_hour"],how="left",validate="one_to_one")
    # Fail closed on source revisions, including missingness changes.
    assert paired.gauge_shift_0.isna().equals(paired.end.isna()),x.station
    err=(paired.gauge_shift_0-paired.end).abs().max()
    assert pd.isna(err) or err<1e-8,(x.station,err)
    audit.append(dict(station=x.station,records=len(d),quarters=len(q),end_hours=int(h.end.notna().sum()),start_hours=int(h.start.notna().sum()),common_hours=int(h[["end","start"]].notna().all(axis=1).sum()),original_matched_hours=len(paired),max_abs_difference=float(err) if pd.notna(err) else None))
    hourly.append(h)
    time.sleep(2)
pd.concat(hourly).to_csv(P/"dual_hourly.csv.gz",index=False,compression="gzip")
pd.concat(quarters).to_csv(P/"valid_quarters.csv.gz",index=False,compression="gzip")
pd.DataFrame(audit).to_csv(P/"audit.csv",index=False)
(P/"request_manifest.json").write_text(json.dumps(log,indent=2))
print("FIXED STATIONS",len(audit))
print(pd.DataFrame(audit).to_string(index=False))
