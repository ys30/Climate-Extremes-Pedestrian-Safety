from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
P=Path("v155_outputs");P.mkdir(exist_ok=True)
p=Path("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(p.read_bytes()).hexdigest()==m["panel_sha256"]
d=pd.read_csv(p)
assert len(d)==303909 and d["count"].sum()==82037 and d.ksi_count.sum()==25529
assert not d.duplicated(["grid","utc_hour"]).any()
assert d.groupby("year")["count"].sum().to_dict()=={2021:14450,2022:17011,2023:16705,2024:16657,2025:17214}
windows={"same":d.rain_same,"prior":d.rain1,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6,"future":d.rain_future}
for name,x in windows.items():
    assert x.notna().all() and x.min()>=-1e-8
    d["mm_"+name]=x.clip(lower=0)
    d["wet_"+name]=(x>=.1-1e-9).astype(int)
d["temperature_C"]=5*d.temp5;d["wind_m_s"]=5*d.wind5
for n in ["hot","cold","wind_ext"]:assert set(d[n].unique())<={0,1}
g=pd.read_csv("revision_coastal_grid_audit.csv")
assert len(g)==200 and g.grid.is_unique and set(g.grid)==set(d.grid)
d=d.merge(g,on="grid",validate="many_to_one")
assert len(d)==303909
samples={"all":d,"exclude2022":d[d.year!=2022],**{str(y):d[d.year==y] for y in range(2021,2026)}}
exposures=[];weather=[];correlations=[];coast=[]
for period,q in samples.items():
    events=int(q["count"].sum());ksi=int(q.ksi_count.sum())
    base=dict(period=period,hours=len(q),events=events,ksi_events=ksi,grids=int(q.grid.nunique()))
    for n in windows:
        x=q["mm_"+n];wet=q["wet_"+n].astype(bool)
        exposures.append(dict(base,window=n,wet_hours=int(wet.sum()),wet_hour_fraction=float(wet.mean()),wet_events=int(q.loc[wet,"count"].sum()),wet_event_fraction=float(q.loc[wet,"count"].sum()/events),wet_ksi_events=int(q.loc[wet,"ksi_count"].sum()),mean_mm=float(x.mean()),sd_mm=float(x.std()),median_mm=float(x.median()),p95_mm=float(x.quantile(.95)),positive_p99_mm=float(x[x>0].quantile(.99))))
    for n in ["temperature_C","wind_m_s","hot","cold","wind_ext"]:
        x=q[n];assert np.isfinite(x).all()
        weather.append(dict(base,variable=n,mean=float(x.mean()),sd=float(x.std()),p05=float(x.quantile(.05)),median=float(x.median()),p95=float(x.quantile(.95)),minimum=float(x.min()),maximum=float(x.max()),event_weighted_mean=float(np.average(x,weights=q["count"]))))
    for scale in ["mm","wet","log1p"]:
        z=q[[("wet_" if scale=="wet" else "mm_")+n for n in windows]].copy()
        z.columns=list(windows)
        if scale=="log1p":z=np.log1p(z)
        for method in ["pearson","spearman"]:
            a=z.corr(method=method)
            for i,n in enumerate(windows):
                for j,k in enumerate(windows):
                    if i<j:correlations.append(dict(period=period,scale=scale,method=method,window_a=n,window_b=k,r=float(a.loc[n,k])))
    for name,mask in {"center_off_land":~q.center_on_land,"square_land_below_50pct":q.land_fraction_25km.lt(.5),"square_land_below_90pct":q.land_fraction_25km.lt(.9),"inland_10km":q.signed_coast_distance_km.ge(10),"inland_25km":q.signed_coast_distance_km.ge(25)}.items():
        coast.append(dict(base,subset=name,subset_grids=int(q.loc[mask,"grid"].nunique()),subset_hours=int(mask.sum()),subset_events=int(q.loc[mask,"count"].sum()),subset_ksi=int(q.loc[mask,"ksi_count"].sum())))
# Use previously fitted log(1+x) coefficients, not a new model. A contrast from zero to x mm is exp(beta*log(1+x)).
a=pd.read_csv("revision_timing_models.csv")
a=a[a.model.str.endswith(":M5_dose")&a.term.str.startswith("log_")].copy()
assert not a.empty
contrasts=[]
for _,row in a.iterrows():
    period,outcome,_=row.model.split(":")
    q=samples[period]
    if outcome=="ksi_collision":q=q[q.groupby("stratum").ksi_count.transform("sum")>0]
    n=row.term.removeprefix("log_")
    x=q["mm_"+n];upper=float(x[x>0].quantile(.99))
    for dose in [.5,2.,5.]:
        k=np.log1p(dose)
        contrasts.append(dict(period=period,outcome=outcome,covariance=row.covariance,window=n,dose_mm=dose,IRR=row.IRR**k,lo=row.lo**k,hi=row.hi**k,coefficient_holm_p=row.holm_p,positive_p99_mm=upper,within_positive_p99=bool(dose<=upper),hours_at_or_above=int((x>=dose).sum())))
for name,records in [("exposure",exposures),("weather",weather),("correlation",correlations),("coastal",coast),("dose_contrasts",contrasts)]:
    z=pd.DataFrame(records);assert not z.empty
    z.to_csv(P/(name+".csv"),index=False)
meta=dict(panel_sha256=m["panel_sha256"],hours=len(d),events=int(d["count"].sum()),ksi_events=int(d.ksi_count.sum()),notes=["Only event-containing matched strata, not all calendar hours; proportions are descriptive, not population exposure prevalence.","Event-weighted fractions count collisions, not pedestrian trips.","Coastal square is a projected 25-km proxy, not native ERA5 land fraction.","Dose contrasts transform the existing M5 coefficient and pointwise CI; Holm p is for original coefficient, not a new independent test. Flag contrasts outside positive 99th percentile.","No causal attributable fraction or prevented collision count estimated."])
(P/"manifest.json").write_text(json.dumps(meta,indent=2))
print(pd.DataFrame(exposures).query("period in ['all','exclude2022']").to_string(index=False))
print(pd.DataFrame(weather).query("period in ['all','exclude2022']").to_string(index=False))
print(pd.DataFrame(coast).query("period in ['all','exclude2022']").to_string(index=False))
print(pd.DataFrame(contrasts).query("period=='exclude2022' and outcome=='all' and covariance=='week'").to_string(index=False))
