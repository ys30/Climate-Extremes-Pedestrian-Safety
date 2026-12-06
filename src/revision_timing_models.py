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

d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
assert d.groupby("year")["count"].sum().to_dict()=={2021:14450,2022:17011,2023:16705,2024:16657,2025:17214}
assert not d.duplicated(["grid","utc_hour"]).any()
for name,a in {"prior":d.rain1,"same":d.rain_same,"future":d.rain_future,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6}.items():
    assert a.notna().all() and a.min()>=-1e-8
    d["wet_"+name]=(a>=.1-1e-9).astype(int)
    d["log_"+name]=np.log1p(a.clip(lower=0))
d["date"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%Y-%m-%d")
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
controls=["temp5","hot","cold","wind5","wind_ext"]
specs={
 "M0_prior":controls+["wet_prior","wet_r13","wet_r36","wet_r624"],
 "M1_same":controls+["wet_same","wet_r13","wet_r36","wet_r624"],
 "M2_disjoint":controls+["wet_same","wet_prior","wet_r13","wet_r36","wet_r624"],
 "M3_future":controls+["wet_same","wet_prior","wet_r13","wet_r36","wet_r624","wet_future"],
 "M5_dose":controls+["log_same","log_prior","log_r13","log_r36","log_r624"]}
out={"models":{},"notes":["Same hour includes post-collision precipitation; future hour is a diagnostic, not a valid causal negative control without additional assumptions.","M2 retains all prior disjoint windows and adds the collision hour; it does not shift aggregated lag boundaries.","Holm within each specification across all coefficients; cross-specification comparisons are sensitivity analyses."]}
for period in ["all","exclude2022"]+[f"exclude{y}" for y in (2021,2023,2024,2025)]+[str(y) for y in range(2021,2026)]:
    q0=d if period=="all" else d[d.year.ne(int(period[7:]))] if period.startswith("exclude") else d[d.year.eq(int(period))]
    for outcome in ["all","ksi_collision"]:
        q=q0.copy()
        if outcome=="ksi_collision": q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
        for spec,cols in specs.items():
            if period not in ("all","exclude2022") and spec not in ("M0_prior","M2_disjoint","M3_future"):continue
            beta,bread,cov,G,grad,scores=fit_all(q,cols)
            mg,ng=meat(scores,[q.grid])
            rec={"events":int(q["count"].sum()),"hours":len(q),"gradient":grad,"covariance":{}}
            for label in ["grid","date","week"]:
                if label=="grid":V=cov;df=G-1
                else:
                    mt,nt=meat(scores,[q[label]])
                    mi,ni=meat(scores,[q.grid,q[label]])
                    V=bread@(mg+mt-mi)@bread;df=min(ng,nt)-1
                V=(V+V.T)/2
                eig=float(np.linalg.eigvalsh(V).min())
                valid=bool(eig>=-1e-10 and (np.diag(V)>0).all())
                z={"valid":valid,"min_eigenvalue":eig,"df":df}
                if valid:
                    se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df);p=2*student_t.sf(abs(beta/se),df)
                    adj=multipletests(p,method="holm")[1]
                    z["terms"]={k:dict(IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])) for i,k in enumerate(cols)}
                rec["covariance"][label]=z
            key=f"{period}:{outcome}:{spec}"
            out["models"][key]=rec
            print(key,rec["events"],flush=True)
Path("revision_timing_models.json").write_text(json.dumps(out,indent=2,allow_nan=False))
flat=[]
for key,rec in out["models"].items():
    for cov,z in rec["covariance"].items():
        for term,v in z.get("terms",{}).items():flat.append(dict(model=key,covariance=cov,term=term,**v))
pd.DataFrame(flat).to_csv("revision_timing_models.csv",index=False)
print(pd.DataFrame(flat).query("model in ['all:all:M2_disjoint','exclude2022:all:M2_disjoint'] and covariance == 'week'").to_string(index=False))
