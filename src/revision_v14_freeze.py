from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
out=Path("revision_freeze");out.mkdir(exist_ok=True)
files=["revision_timing_models.csv","revision_future_dose_terms.csv","revision_future_dose_contrasts.csv","revision_spatial_hac_terms.csv","revision_spatial_hac_contrasts.csv","revision_calendar_terms.csv","revision_station_regression.csv"]
t,f,c,h,hc,k,s=[pd.read_csv(p) for p in files]
checks=[]
def check(name,ok):
    checks.append({"check":name,"pass":bool(ok)})
    assert ok,name
def unique(q,**kw):
    for key,val in kw.items():q=q[q[key].eq(val)]
    assert len(q)==1,(kw,len(q))
    return q.iloc[0]
def equal(a,b,fields,tol=3e-6):
    return all(np.isclose(float(a[v]),float(b[v]),rtol=tol,atol=tol) for v in fields)
terms=["rain_light","rain_moderate","rain_strong"]
for period,events in [("all",82037),("exclude2022",65026)]:
    for outcome in ["all","ksi_collision"]:
        for term in terms:
            a=unique(f,period=period,outcome=outcome,spec="category",covariance="week",term=term)
            b=unique(k,period=period,outcome=outcome,spec="category_future",covariance="week",term=term)
            check(f"calendar reference {period} {outcome} {term}",equal(a,b,["IRR","lo","hi","holm_p"]))
            for km in [0,50,100,200]:
                z=unique(h,period=period,outcome=outcome,spec="category_future",km=km,term=term)
                check(f"HAC coefficient {period} {outcome} {term} {km}",equal(a,z,["IRR"]))
        for model,spec in [("M2_disjoint","binary"),("M3_future","binary_future")]:
            a=unique(t,model=f"{period}:{outcome}:{model}",covariance="week",term="wet_same")
            for km in [0,50,100,200]:
                z=unique(h,period=period,outcome=outcome,spec=spec,km=km,term="wet_same")
                check(f"binary coefficient {period} {outcome} {spec} {km}",equal(a,z,["IRR"]))
        if outcome=="all":
            check(f"event total {period}",int(unique(k,period=period,outcome=outcome,spec="binary_future",covariance="week",term="wet_same").events)==events)
for period in ["all","exclude2022"]:
    for outcome in ["all","ksi_collision"]:
        for intensity in ["trace_light","light","moderate","strong","heavy"]:
            a=unique(c,period=period,outcome=outcome,covariance="week",intensity=intensity)
            for km in [0,50,100,200]:
                z=unique(hc,period=period,outcome=outcome,km=km,intensity=intensity)
                check(f"contrast coefficient {period} {outcome} {intensity} {km}",equal(a,z,["ratio"]))
q=k[k.outcome.eq("all")&k.spec.eq("category_future")&k.covariance.eq("week")&k.term.isin(terms)]
check("calendar 27 main estimates",len(q)==27 and q.holm_p.lt(.05).all())
q.to_csv(out/"calendar_main.csv",index=False)
h.to_csv(out/"spatial_hac_all.csv",index=False)
hc.to_csv(out/"spatial_contrasts_all.csv",index=False)
k.to_csv(out/"calendar_all.csv",index=False)
for km in [10,20,30]:
    for outcome in ["all","ksi_collision"]:
        a=unique(s,model="S1_matched_ERA5",outcome=outcome,km=km,covariance="grid",term="wet_same")
        b=unique(s,model="S2_matched_NOAA_exploratory",outcome=outcome,km=km,covariance="grid",term="wet_station")
        check(f"station matched sample {outcome} {km}",equal(a,b,["events","hours","strata","grids","stations"],0))
for p,df in zip(files,[t,f,c,h,hc,k,s]):
    for field in ["IRR","ratio"]:
        if field not in df:continue
        z=df.dropna(subset=[field])
        check(f"interval integrity {p}",bool(((z.lo>0)&(z.lo<=z[field])&(z[field]<=z.hi)&z.holm_p.between(0,1)).all()))
manifest={"checks":checks,"passed":len(checks),"input_sha256":{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in files},"scope":"Numerical cross-artifact consistency only; not manuscript-wide verification or external validation."}
(out/"freeze_audit.json").write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))
