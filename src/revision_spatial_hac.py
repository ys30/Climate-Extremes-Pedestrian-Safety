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
out=[];contrasts=[];audits=[]
for period in ["all","exclude2022"]:
    for outcome in ["all","ksi_collision"]:
        q=d.copy() if period=="all" else d[d.year.ne(2022)].copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
        for spec,cols in specs.items():
            beta,bread,cov,G,grad,row=fit_all(q,cols)
            scores=pd.DataFrame(row).assign(grid=q.grid.to_numpy()).groupby("grid",sort=True).sum()
            assert len(scores)==G
            S=scores.to_numpy()
            coords=np.radians(np.array([ast.literal_eval(g) for g in scores.index]))
            lat,lon=coords.T
            a=np.sin((lat[:,None]-lat[None,:])/2)**2+np.cos(lat[:,None])*np.cos(lat[None,:])*np.sin((lon[:,None]-lon[None,:])/2)**2
            dist=6371*2*np.arcsin(np.sqrt(np.clip(a,0,1)))
            assert np.allclose(G/(G-1)*bread@S.T@S@bread,cov,atol=1e-10)
            for km in [0,50,100,200]:
                W=np.eye(G) if km==0 else np.maximum(1-dist/km,0)
                V=G/(G-1)*bread@S.T@W@S@bread;V=(V+V.T)/2
                eig=float(np.linalg.eigvalsh(V).min())
                valid=bool(eig>=-1e-10 and (np.diag(V)>0).all())
                rec=dict(period=period,outcome=outcome,spec=spec,km=km,valid=valid,min_eigenvalue=eig,events=int(q["count"].sum()),grids=G,gradient=grad,mean_neighbors=float((W>0).sum(axis=1).mean()-1))
                audits.append(rec)
                if not valid:continue
                se=np.sqrt(np.diag(V));distn=student_t(G-1) if km==0 else norm
                crit=distn.ppf(.975);p=2*distn.sf(abs(beta/se));adj=multipletests(p,method="holm")[1]
                for i,k in enumerate(cols):
                    out.append(dict(rec,term=k,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])))
                if spec=="category_future":
                    rr=[]
                    for n in names[1:]:
                        c=np.zeros(len(cols));c[cols.index("rain_"+n)]=1;c[cols.index("future_"+n)]=-1
                        v=float(c@V@c)
                        if v<=0:break
                        est=float(c@beta);sd=np.sqrt(v)
                        rr.append(dict(rec,intensity=n,ratio=float(np.exp(est)),lo=float(np.exp(est-crit*sd)),hi=float(np.exp(est+crit*sd)),p=float(2*distn.sf(abs(est/sd)))))
                    if len(rr)==5:
                        for rr0,ap in zip(rr,multipletests([x["p"] for x in rr],method="holm")[1]):contrasts.append(dict(rr0,holm_p=float(ap)))
pd.DataFrame(out).to_csv("revision_spatial_hac_terms.csv",index=False)
pd.DataFrame(contrasts).to_csv("revision_spatial_hac_contrasts.csv",index=False)
Path("revision_spatial_hac_audit.json").write_text(json.dumps(audits,indent=2,allow_nan=False))
z=pd.DataFrame(out)
print(z[z.term.isin(["wet_same","rain_light","rain_moderate","rain_strong"]) & z.outcome.eq("all")].to_string(index=False))
print(pd.DataFrame(contrasts).to_string(index=False))
