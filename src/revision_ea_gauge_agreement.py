from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
P=Path("ea_agreement");P.mkdir(exist_ok=True)
A=Path("expanded")
dirs=sorted(A.glob("revision-ea-gauge-expand-*"))
assert len(dirs)==8,dirs
audit=pd.concat([pd.read_csv(d/"pilot_audit.csv") for d in dirs],ignore_index=True)
assert len(audit)==471 and audit.station.is_unique
flags=pd.concat([pd.read_csv(d/"quality_flags.csv") for d in dirs],ignore_index=True)
h=pd.concat([pd.read_csv(d/"candidate_hourly.csv") for d in dirs],ignore_index=True)
assert not h.duplicated(["station","hour_end"]).any()
assert h.mm.ge(0).all() and np.isfinite(h.mm).all()
c=pd.read_csv(dirs[0]/"nearest_candidates.csv")
assert len(c)==548 and c.station.nunique()==471
for d in dirs[1:]:assert (d/"nearest_candidates.csv").read_bytes()==(dirs[0]/"nearest_candidates.csv").read_bytes()
check=h.groupby("station").mm.agg(["size",lambda x:x.gt(0).sum()])
check.columns=["actual_hours","actual_positive"]
a=audit.merge(check,left_on="station",right_index=True,how="left")
for n,m in [("complete_hours","actual_hours"),("positive_hours","actual_positive")]:
    assert a.loc[a.status.eq("read"),n].eq(a.loc[a.status.eq("read"),m].fillna(0)).all()
a["eligible"]=a.status.eq("read")&a.coverage.ge(.7)&a.positive_hours.gt(0)
a.to_csv(P/"station_audit.csv",index=False)
flags.to_csv(P/"quality_flags.csv",index=False)
print("STATION SUMMARY",json.dumps(dict(candidates=len(a),read=int(a.status.eq("read").sum()),failed=int(a.status.ne("read").sum()),zero=int(a.complete_hours.eq(0).sum()),eligible=int(a.eligible.sum()))))
panelpath=Path("panel/revision_timing_full.csv.gz")
manifest=json.loads(Path("panel/revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(panelpath.read_bytes()).hexdigest()==manifest["panel_sha256"]
p=pd.read_csv(panelpath)
p=p[p.year.eq(2024)].copy()
assert p["count"].sum()==16657 and p.ksi_count.sum()==5176 and p.grid.nunique()==200
p["utc_hour"]=pd.to_datetime(p.utc_hour,utc=True)
h=h[h.station.isin(a.loc[a.eligible,"station"])].copy()
h["hour_end"]=pd.to_datetime(h.hour_end,utc=True)
links=c[c.station.isin(h.station)].copy()
results=[];shifts=[];metrics=[];selected=[];pairs=[]
for radius in [10,20,30]:
    sel=links[links.distance_km.le(radius)].sort_values(["distance_km","station"]).drop_duplicates("grid")
    sel=sel.assign(radius=radius)
    selected.append(sel)
    q=p.merge(sel[["grid","station","distance_km"]],on="grid",validate="many_to_one")
    # End label assumed; one-quarter alternative is not inferable from hourly data alone.
    # Integer-hour shifts are diagnostics, not a method for choosing the exposure definition.
    for k in [-2,-1,0,1,2]:
        tmp=h[["station","hour_end","mm"]].copy()
        tmp["utc_hour"]=tmp.hour_end-pd.Timedelta(hours=1+k)
        q=q.merge(tmp[["station","utc_hour","mm"]].rename(columns={"mm":f"gauge_shift_{k}"}),on=["station","utc_hour"],how="left",validate="many_to_one")
    z=q[q.gauge_shift_0.notna()].copy()
    common=q.dropna(subset=[f"gauge_shift_{k}" for k in [-2,-1,0,1,2]])
    def corr(x,y):
        return float(x.corr(y)) if len(x)>1 and x.std()>0 and y.std()>0 else None
    for k in [-2,-1,0,1,2]:
        shifts.append(dict(radius=radius,shift=k,n=len(common),grids=common.grid.nunique(),pearson=corr(common.rain_same,common[f"gauge_shift_{k}"])))
    for t in [.1,.2,.5,1.]:
        x=z.rain_same.ge(t-1e-9);y=z.gauge_shift_0.ge(t-1e-9)
        metrics.append(dict(radius=radius,threshold=t,n=len(z),era_wet=int(x.sum()),gauge_wet=int(y.sum()),both_wet=int((x&y).sum()),both_dry=int((~x&~y).sum()),era_only=int((x&~y).sum()),gauge_only=int((~x&y).sum())))
    # Complete outcome-containing strata for same-sample replacement regression.
    complete=q.groupby("stratum").gauge_shift_0.transform(lambda x:x.notna().all())
    model=q[complete].copy()
    results.append(dict(radius=radius,matched_grids=sel.grid.nunique(),stations=sel.station.nunique(),eligible_hours=len(q),paired_hours=len(z),coverage=len(z)/len(q) if len(q) else 0,paired_events=int(z["count"].sum()),complete_stratum_hours=len(model),complete_stratum_events=int(model["count"].sum()),complete_stratum_ksi=int(model.ksi_count.sum()),complete_stratum_grids=model.grid.nunique(),pearson=corr(z.rain_same,z.gauge_shift_0),mean_era=z.rain_same.mean(),mean_gauge=z.gauge_shift_0.mean()))
    pairs.append(q.assign(radius=radius,complete_stratum=complete))
for name,rows in [("coverage",results),("shift_diagnostics",shifts),("threshold_agreement",metrics)]:
    df=pd.DataFrame(rows);df.to_csv(P/(name+".csv"),index=False);print(name);print(df.to_string(index=False))
pd.concat(selected).to_csv(P/"selected_stations.csv",index=False)
pd.concat(pairs).to_csv(P/"matched_panel.csv.gz",index=False,compression="gzip")
(P/"manifest.json").write_text(json.dumps({"panel_sha256":manifest["panel_sha256"],"matched_sha256":hashlib.sha256((P/"matched_panel.csv.gz").read_bytes()).hexdigest(),"source_run":48395244531,"notes":["2024 only; station availability and geographic proximity determine selection, not outcomes or agreement.","Candidate set restricted to three nearest stations within 30km. One fixed eligible station per grid and radius; no hourwise switching.","Strict Good/Complete and complete four-quarter accumulation, coverage >=70% and at least one positive hour.","End-labelled quarter accumulation is an assumption, not yet independently documented. Integer-hour shift diagnostics cannot resolve 15-minute label ambiguity.","Complete strata retained for replacement; no missing gauge values set to zero. No regression or formal validation claim yet."]},indent=2))
