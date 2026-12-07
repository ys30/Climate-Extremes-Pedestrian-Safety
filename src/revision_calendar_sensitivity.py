import json,math,hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import t as student_t, chi2
from statsmodels.stats.multitest import multipletests
from statsmodels.discrete.conditional_models import ConditionalPoisson

def fit_all(sub,cols):
    x=sub[cols].to_numpy(dtype=float); y=sub["count"].to_numpy(dtype=float)
    # Vectorized ragged strata padded to a common width, with zero probability for padding.
    groups=list(sub.groupby("stratum",sort=False).indices.values())
    width=max(map(len,groups)); n=len(groups); k=len(cols)
    X=np.zeros((n,width,k)); Y=np.zeros((n,width)); mask=np.zeros((n,width),dtype=bool)
    gids=[]
    for i,idx in enumerate(groups):
        X[i,:len(idx)]=x[idx]; Y[i,:len(idx)]=y[idx]; mask[i,:len(idx)]=True
        gids.append(sub.iloc[idx[0]].grid)
    totals=Y.sum(axis=1); assert (totals>0).all()
    def evaluate(beta):
        eta=X@beta
        z=np.where(mask,eta,-np.inf); mx=z.max(axis=1)
        p=np.exp(z-mx[:,None]); den=p.sum(axis=1); p/=den[:,None]
        ll=(Y*eta).sum()-np.sum(totals*(mx+np.log(den)))
        score=np.einsum("ij,ijk->ik",Y-totals[:,None]*p,X)
        return ll,score,p
    scale=float(totals.sum())
    def objective(beta):
        ll,score,_=evaluate(beta)
        return -ll/scale,-score.sum(axis=0)/scale
    opt=minimize(objective,np.zeros(k),jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":300})
    beta=opt.x; ll,score,p=evaluate(beta)
    grad=float(np.max(np.abs(score.sum(axis=0)))/scale)
    assert grad<1e-7 and np.isfinite(beta).all(),str(opt.message)
    centered=X-np.einsum("ij,ijk->ik",p,X)[:,None,:]
    info=np.einsum("i,ij,ijk,ijl->kl",totals,p,centered,centered)
    bread=np.linalg.inv(info); assert np.linalg.eigvalsh(info).min()>0
    bygrid=defaultdict(lambda:np.zeros(k))
    for g,v in zip(gids,score):bygrid[g]+=v
    G=len(bygrid); assert G>1
    cov=G/(G-1)*bread@sum(np.outer(v,v) for v in bygrid.values())@bread
    # Allocate the exact conditional score to hours using stratum-centred predictors.
    # Stratum sum is invariant to centering because residuals sum to zero.
    contributions=(Y-totals[:,None]*p)[:,:,None]*centered
    row_scores=np.zeros((len(sub),k))
    for i,idx in enumerate(groups):row_scores[idx]=contributions[i,:len(idx)]
    assert np.allclose(row_scores.sum(axis=0),score.sum(axis=0),atol=1e-7)
    return beta,bread,cov,G,grad,row_scores

def meat(scores,keys):
    q=pd.DataFrame(scores)
    for i,key in enumerate(keys):q["group"+str(i)]=np.asarray(key)
    sums=q.groupby(["group"+str(i) for i in range(len(keys))],sort=False).sum().to_numpy()
    n=len(sums)
    assert n>1
    return (n/(n-1))*(sums.T@sums),n


import ast
from scipy.stats import norm
d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
assert d["count"].sum()==82037 and not d.duplicated(["grid","utc_hour"]).any()
for n,a in {"same":d.rain_same,"prior":d.rain1,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6,"future":d.rain_future}.items():
    assert a.notna().all() and a.min()>=-1e-8
    d["wet_"+n]=(a>=.1-1e-9).astype(int)
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
names=["dry","trace_light","light","moderate","strong","heavy"]
for prefix,raw in [("rain",d.rain_same),("future",d.rain_future)]:
    z=pd.cut(raw,bins=bins,labels=names,right=False);assert z.notna().all()
    for n in names[1:]:d[prefix+"_"+n]=(z==n).astype(int)
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624"]
specs={"binary":controls+["wet_same"],"binary_future":controls+["wet_same","wet_future"],"category_future":controls+["rain_"+n for n in names[1:]]+["future_"+n for n in names[1:]]}

# Common calendar dates, not a jurisdiction-specific bank-holiday calendar.
# Christmas/New Year and Easter windows are fixed calendar sensitivity exclusions.
from dateutil.easter import easter
local=pd.to_datetime(d.utc_hour,utc=True).dt.tz_convert("Europe/London")
day=local.dt.date
easter_dates={easter(y)+pd.Timedelta(days=k) for y in range(2021,2026) for k in [-2,-1,0,1]}
holiday=((local.dt.month==12)&(local.dt.day>=24))|((local.dt.month==1)&(local.dt.day<=2))|day.isin(easter_dates)
early2021=(local.dt.year==2021)&(local.dt.month<=6)
masks={"all":np.ones(len(d),bool),"exclude2022":d.year.ne(2022),
       "exclude_common_holiday_windows":~holiday,
       "exclude_early2021":~early2021,
       "exclude_2021":d.year.ne(2021),
       "exclude2022_and_holidays":d.year.ne(2022)&~holiday,
       "exclude2022_and_early2021":d.year.ne(2022)&~early2021,
       "exclude2021_2022":~d.year.isin([2021,2022]),
       "exclude2022_early2021_holidays":d.year.ne(2022)&~early2021&~holiday}
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
out=[];audit=[]
for period,mask in masks.items():
    for outcome in ["all","ksi_collision"]:
        q=d[mask].copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        # Restrict eligible hours equally for cases and controls, recondition on retained counts.
        before=int(q["count"].sum())
        sums=q.groupby("stratum")["count"].transform("sum")
        sizes=q.groupby("stratum")["count"].transform("size")
        q=q[(sums>0)&(sizes>=2)].reset_index(drop=True)
        audit.append(dict(period=period,outcome=outcome,hours=len(q),events=int(q["count"].sum()),events_before_stratum_filter=before,strata=int(q.stratum.nunique()),grids=int(q.grid.nunique()),holiday_rows_removed=int((holiday&~mask).sum()),early2021_rows_removed=int((early2021&~mask).sum())))
        for spec in ["binary_future","category_future"]:
            cols=specs[spec]
            if (q[cols].nunique()<2).any():
                audit.append(dict(period=period,outcome=outcome,spec=spec,status="constant_covariate"));continue
            beta,bread,cov,G,grad,row=fit_all(q,cols)
            mg,ng=meat(row,[q.grid]);mt,nt=meat(row,[q.week]);mi,ni=meat(row,[q.grid,q.week])
            for label,V,df in [("grid",cov,G-1),("week",bread@(mg+mt-mi)@bread,min(ng,nt)-1)]:
                V=(V+V.T)/2
                valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
                rec=dict(period=period,outcome=outcome,spec=spec,covariance=label,valid=valid,events=int(q["count"].sum()),hours=len(q),gradient=grad)
                if not valid:out.append(rec);continue
                se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df)
                p=2*student_t.sf(abs(beta/se),df);adj=multipletests(p,method="holm")[1]
                for i,k in enumerate(cols):out.append(dict(rec,term=k,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])))
pd.DataFrame(out).to_csv("revision_calendar_terms.csv",index=False)
Path("revision_calendar_audit.json").write_text(json.dumps(audit,indent=2))
z=pd.DataFrame(out)
print(z[z.covariance.eq("week") & z.outcome.eq("all") & z.term.isin(["wet_same","rain_light","rain_moderate","rain_strong"])].to_string(index=False))
print(json.dumps(audit,indent=2))
