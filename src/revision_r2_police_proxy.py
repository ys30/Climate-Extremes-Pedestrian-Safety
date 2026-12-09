import json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
P=Path("v173_proxy");P.mkdir(exist_ok=True)
p=Path("v172_link/linked_events.csv.gz")
m=json.loads(Path("v172_link/manifest.json").read_text())
assert hashlib.sha256(p.read_bytes()).hexdigest()==m["linked_sha256"]
e=pd.read_csv(p)
assert len(e)==82037 and e.any_ksi.sum()==25529
# Restrict weather comparisons to unambiguous fine/rain codes; snow/fog/other/unknown excluded.
# Surface comparison uses dry vs wet/damp only, not snow, ice, flood or unknown.
# Police records are collision-only proxies and not meteorological reference measurements.
e["police_rain"]=e.weather.map({1:0,4:0,2:1,5:1})
e["police_wet_surface"]=e.surface.map({1:0,2:1})
e["pre60"]=(1-e.minute/60)*e.rain1+e.minute/60*e.rain_same
e["post60"]=(1-e.minute/60)*e.rain_same+e.minute/60*e.rain_future
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
labels=["<0.1","0.1-<0.5","0.5-<1","1-<2","2-<5",">=5"]
e["intensity"]=pd.cut(e.rain_same,bins,labels=labels,right=False)
assert e.intensity.notna().all()
periods={"all":e,"exclude2022":e[e.year.ne(2022)]}
periods.update({str(y):e[e.year.eq(y)] for y in range(2021,2026)})
rows=[];binsout=[];cross=[]
for period,a in periods.items():
    for half,b in [("all",a),("early",a[a.minute.lt(30)]),("late",a[a.minute.ge(30)]),("exclude_0_30",a[~a.minute.isin([0,30])])]:
        for proxy in ["police_rain","police_wet_surface"]:
            q=b[b[proxy].notna()]
            y=q[proxy].astype(bool)
            for window in ["rain_same","rain1","rain_future","pre60","post60"]:
                for threshold in [.1,.2,.5,1.]:
                    x=q[window].ge(threshold-1e-9)
                    tp=int((x&y).sum());tn=int((~x&~y).sum());fp=int((x&~y).sum());fn=int((~x&y).sum())
                    n=len(q);assert tp+tn+fp+fn==n
                    div=lambda a,b:a/b if b else None
                    pe=((tp+fp)*(tp+fn)+(tn+fn)*(tn+fp))/n**2
                    agreement=(tp+tn)/n
                    rows.append(dict(period=period,half=half,proxy=proxy,window=window,threshold=threshold,n=n,excluded=len(b)-n,tp=tp,tn=tn,fp=fp,fn=fn,agreement=agreement,kappa=div(agreement-pe,1-pe),proxy_positive_fraction=y.mean(),era_positive_fraction=x.mean(),proxy_positive_given_era_positive=div(tp,tp+fp),era_positive_given_proxy_positive=div(tp,tp+fn),era_negative_given_proxy_negative=div(tn,tn+fp)))
            for label,g in b.groupby("intensity",observed=False):
                valid=g[proxy].dropna()
                binsout.append(dict(period=period,half=half,proxy=proxy,intensity=str(label),events=len(g),known=len(valid),positive=int(valid.sum()),positive_fraction=valid.mean()))
    for (w,s),g in a.groupby(["weather","surface"],dropna=False):
        cross.append(dict(period=period,weather=w,surface=s,events=len(g)))
for name,records in [("agreement",rows),("intensity_proxy",binsout),("weather_surface_codes",cross)]:
    pd.DataFrame(records).to_csv(P/(name+".csv"),index=False)
print(pd.DataFrame(rows).query("period=='all' and half=='all' and window=='rain_same'").to_string(index=False))
print(pd.DataFrame(binsout).query("period=='all' and half=='all'").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(linked_sha256=m["linked_sha256"],weather_codes={"negative":[1,4],"positive":[2,5],"excluded":[-1,3,6,7,8,9]},surface_codes={"negative":[1],"positive":[2],"excluded":[-1,3,4,5,9]},source="DfT STATS20 and road safety open data guide: https://www.gov.uk/guidance/road-accident-and-safety-statistics-guidance",notes=["Collision-only conditional agreement, not validation in comparison hours; no gold standard assumed.","Fine does not necessarily mean no precipitation; police coding reflects driving conditions.","Wet/damp surface can persist after precipitation.","Interpolated exposures assume uniform rainfall within hourly windows.","Descriptive comparisons only; threshold selection not optimized for significance."]),indent=2))
