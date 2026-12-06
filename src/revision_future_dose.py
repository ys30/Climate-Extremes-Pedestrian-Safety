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


from scipy.stats import chi2
d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
assert d["count"].sum()==82037
assert not d.duplicated(["grid","utc_hour"]).any()
for name,a in {"prior":d.rain1,"same":d.rain_same,"future":d.rain_future,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6}.items():
    assert a.notna().all() and a.min()>=-1e-8
    d["wet_"+name]=(a>=.1-1e-9).astype(int)
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
d["date"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%Y-%m-%d")
# Fixed intensity classes in mm per hour; no outcome-dependent threshold selection.
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
names=["dry","trace_light","light","moderate","strong","heavy"]
d["intensity"]=pd.cut(d.rain_same,bins=bins,labels=names,right=False)
assert d.intensity.notna().all()
for n in names[1:]:d["rain_"+n]=(d.intensity==n).astype(int)
# A continuous piecewise-linear log-dose curve, with fixed knots at 0.5, 2 mm/h.
x=np.log1p(d.rain_same.clip(lower=0))
d["dose"]=x
for i,k in enumerate([.5,2.]):d[f"hinge{i}"]=np.maximum(0,x-np.log1p(k))
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624"]
out=[]; curves=[]; audits=[]; contrasts=[]
# Future intensity is included on the same scale as current intensity.
d["future_intensity"]=pd.cut(d.rain_future,bins=bins,labels=names,right=False)
assert d.future_intensity.notna().all()
for n in names[1:]:d["future_"+n]=(d.future_intensity==n).astype(int)
f=np.log1p(d.rain_future.clip(lower=0));d["future_dose"]=f
for i,k in enumerate([.5,2.]):d[f"future_hinge{i}"]=np.maximum(0,f-np.log1p(k))
for period in ["all","exclude2022"]:
    q0=d if period=="all" else d[d.year!=2022]
    for outcome in ["all","ksi_collision"]:
        q=q0.copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
        support=q.groupby("intensity",observed=False).agg(hours=("count","size"),events=("count","sum"),grids=("grid","nunique"))
        audits.append({"period":period,"outcome":outcome,"support":support.reset_index().to_dict("records")})
        for spec,extra in [("category",["rain_"+n for n in names[1:]]),("spline",["dose","hinge0","hinge1"])]:
            future=["future_"+n for n in names[1:]] if spec=="category" else ["future_dose","future_hinge0","future_hinge1"]
            cols=controls+extra+future
            beta,bread,cov,G,grad,scores=fit_all(q,cols)
            mg,ng=meat(scores,[q.grid])
            for label in ["grid","date","week"]:
                if label=="grid":V=cov;df=G-1
                else:
                    mt,nt=meat(scores,[q[label]]);mi,ni=meat(scores,[q.grid,q[label]])
                    V=bread@(mg+mt-mi)@bread;df=min(ng,nt)-1
                V=(V+V.T)/2
                valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
                rec=dict(period=period,outcome=outcome,spec=spec,covariance=label,valid=valid,gradient=grad,events=int(q["count"].sum()))
                if not valid:out.append(rec);continue
                se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df);p=2*student_t.sf(abs(beta/se),df)
                adj=multipletests(p,method="holm")[1]
                for j,n in enumerate(cols):
                    out.append(dict(rec,term=n,IRR=float(np.exp(beta[j])),lo=float(np.exp(beta[j]-crit*se[j])),hi=float(np.exp(beta[j]+crit*se[j])),p=float(p[j]),holm_p=float(adj[j])))
                if spec=="category":
                    raw=[]
                    for n in names[1:]:
                        c=np.zeros(len(cols));c[cols.index("rain_"+n)]=1;c[cols.index("future_"+n)]=-1
                        est=float(c@beta);sd=float(np.sqrt(c@V@c));pv=float(2*student_t.sf(abs(est/sd),df))
                        raw.append(dict(rec,intensity=n,ratio=float(np.exp(est)),lo=float(np.exp(est-crit*sd)),hi=float(np.exp(est+crit*sd)),p=pv))
                    for row,adjp in zip(raw,multipletests([v["p"] for v in raw],method="holm")[1]):contrasts.append(dict(row,holm_p=float(adjp)))
                if spec=="spline":
                    idx=[cols.index("hinge0"),cols.index("hinge1")];b=beta[idx];W=V[np.ix_(idx,idx)]
                    if np.linalg.eigvalsh(W).min()>0:
                        rec["nonlinearity_wald_p"]=float(chi2.sf(b@np.linalg.solve(W,b),2))
                    # Pointwise CIs; limit reported curve to observed positive 99th percentile.
                    upper=float(q.loc[q.rain_same>0,"rain_same"].quantile(.99))
                    for dose in sorted(set(np.linspace(0,upper,51).tolist()+[v for v in [.1,.5,1.,2.,5.] if v<=upper])):
                        z=np.log1p(dose);c=np.zeros(len(cols));c[[cols.index(n) for n in ["dose","hinge0","hinge1"]]]=[z,max(0,z-np.log1p(.5)),max(0,z-np.log1p(2.))]
                        est=float(c@beta);s=float(np.sqrt(max(0,c@V@c)))
                        curves.append(dict(rec,dose_mm=float(dose),IRR=float(np.exp(est)),lo=float(np.exp(est-crit*s)),hi=float(np.exp(est+crit*s)),support_upper_mm=upper))
pd.DataFrame(out).to_csv("revision_future_dose_terms.csv",index=False)
pd.DataFrame(curves).to_csv("revision_future_dose_curves.csv",index=False)
Path("revision_future_dose_support.json").write_text(json.dumps(audits,indent=2))

pd.DataFrame(contrasts).to_csv("revision_future_dose_contrasts.csv",index=False)
print(pd.DataFrame(contrasts).query("covariance=='week'").to_string(index=False))
print(pd.DataFrame(out).query("covariance=='week' and spec=='category'").to_string(index=False))
print(json.dumps(audits,indent=2))
