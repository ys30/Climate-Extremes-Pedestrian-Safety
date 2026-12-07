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


# Separate conditional occurrence models for mutually exclusive outcomes.
# Joint sandwich retains covariance between outcome-specific estimators.
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
assert (d.ksi_count>=0).all() and (d.ksi_count<=d["count"]).all()
assert d.ksi_count.sum()==25529
d["nonksi_count"]=d["count"]-d.ksi_count
out=[];audit=[]
for period in ["all","exclude2022","exclude2023"]:
    q=d.copy() if period=="all" else d[d.year.ne(int(period[-4:]))].copy()
    for spec in ["binary_future","category_future"]:
        cols=specs[spec];k=len(cols)
        fits=[]
        for outcome in ["ksi_count","nonksi_count"]:
            sub=q.copy();sub["count"]=sub[outcome]
            sub=sub[sub.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
            beta,bread,cov,G,grad,row=fit_all(sub,cols)
            fits.append((sub,beta,bread,cov,grad,row))
        # Stack scores on the original hour support, using zeros only for strata
        # with no events of that outcome (zero conditional score).
        idx=pd.MultiIndex.from_frame(q[["grid","utc_hour"]])
        assert idx.is_unique
        stacked=[];B=np.zeros((2*k,2*k))
        for i,(sub,beta,bread,cov,grad,row) in enumerate(fits):
            v=pd.DataFrame(row,index=pd.MultiIndex.from_frame(sub[["grid","utc_hour"]]))
            stacked.append(v.reindex(idx,fill_value=0).to_numpy())
            B[i*k:(i+1)*k,i*k:(i+1)*k]=bread
        scores=np.column_stack(stacked)
        beta=np.concatenate([x[1] for x in fits])
        mg,ng=meat(scores,[q.grid]);mt,nt=meat(scores,[q.week]);mi,ni=meat(scores,[q.grid,q.week])
        # Joint grid estimator uses common cluster correction; compare uncorrected blocks.
        for i,(sub,bb,br,cv,grad,row) in enumerate(fits):
            own=sub.grid.nunique()
            block=(B@mg@B)[i*k:(i+1)*k,i*k:(i+1)*k]
            assert np.allclose(block*(ng-1)/ng*own/(own-1),cv,atol=1e-9)
        meta=dict(period=period,spec=spec,ksi_events=int(q.ksi_count.sum()),nonksi_events=int(q.nonksi_count.sum()),grid_clusters=ng,week_clusters=nt,ksi_gradient=fits[0][4],nonksi_gradient=fits[1][4])
        for label,M,df in [("grid",mg,ng-1),("week",mg+mt-mi,min(ng,nt)-1)]:
            V=B@M@B;V=(V+V.T)/2
            eig=float(np.linalg.eigvalsh(V).min())
            valid=bool(eig>=-1e-10 and (np.diag(V)>0).all())
            rec=dict(meta,covariance=label,min_eigenvalue=eig,valid=valid)
            audit.append(rec)
            if not valid:continue
            C=np.column_stack([np.eye(k),-np.eye(k)])
            diff=C@beta;D=C@V@C.T
            if not (np.diag(D)>0).all():continue
            se=np.sqrt(np.diag(D));crit=student_t.ppf(.975,df)
            p=2*student_t.sf(abs(diff/se),df);adj=multipletests(p,method="holm")[1]
            focus=[i for i,n in enumerate(cols) if n=="wet_same" or n.startswith("rain_")]
            focus_p=multipletests(p[focus],method="holm")[1]
            fp=dict(zip(focus,focus_p))
            for i,n in enumerate(cols):
                out.append(dict(rec,term=n,ksi_IRR=float(np.exp(beta[i])),nonksi_IRR=float(np.exp(beta[k+i])),ratio=float(np.exp(diff[i])),lo=float(np.exp(diff[i]-crit*se[i])),hi=float(np.exp(diff[i]+crit*se[i])),p=float(p[i]),holm_all=float(adj[i]),holm_current=float(fp[i]) if i in fp else None))
            E=D[np.ix_(focus,focus)];v=diff[focus]
            if np.linalg.eigvalsh(E).min()>0:
                audit.append(dict(rec,test="joint_current",wald=float(v@np.linalg.solve(E,v)),df=len(focus),p=float(chi2.sf(v@np.linalg.solve(E,v),len(focus)))))
pd.DataFrame(out).to_csv("revision_ksi_contrast_terms.csv",index=False)
Path("revision_ksi_contrast_audit.json").write_text(json.dumps(audit,indent=2,allow_nan=False))
z=pd.DataFrame(out)
assert not z.empty
print(z[z.term.str.startswith("rain_")|z.term.eq("wet_same")].to_string(index=False))
print(json.dumps(audit,indent=2))
