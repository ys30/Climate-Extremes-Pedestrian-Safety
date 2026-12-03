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
    return beta,bread,cov,G,grad,bygrid

panels=[]; manifests=[]
for year in (2021,2022,2023,2024,2025):
    seen=set()
    for batch in range(10):
        stem=f"occurrence_o4_{year}_{batch:02d}"
        p=Path("parts")/(stem+".csv.gz")
        m=json.loads((Path("parts")/(stem+".json")).read_text())
        assert m["year"]==year and m["batch"]==batch
        assert hashlib.sha256(p.read_bytes()).hexdigest()==m["panel_sha256"]
        grids={tuple(g) for g in m["grids"]}
        assert len(grids)==20 and not seen.intersection(grids)
        seen.update(grids)
        q=pd.read_csv(p)
        assert q.year.eq(year).all() and len(q)==m["hours"] and q["count"].sum()==m["collisions"] and q.ksi_count.sum()==m["ksi_collisions"]
        assert set(q.grid).issubset({str(g) for g in grids})
        panels.append(q);manifests.append(m)
    assert len(seen)==200
d=pd.concat(panels,ignore_index=True)
assert d.groupby("year")["count"].sum().to_dict()=={2021:14450,2022:17011,2023:16705,2024:16657,2025:17214}
assert d["count"].sum()==82037
assert (d.ksi_count<=d["count"]).all()
assert not d.duplicated(["grid","utc_hour"]).any()
for name,arr in [("r01",d.rain1),("r13",d.rain3-d.rain1),("r36",d.rain6-d.rain3),("r624",d.rain24-d.rain6)]:
    assert arr.min()>-1e-8
    d[name]=arr.clip(lower=0)
    d["wet_"+name]=(d[name]>=.1-1e-9).astype(int)
    d["log_"+name]=np.log1p(d[name])
assert np.allclose(d[["r01","r13","r36","r624"]].sum(axis=1),d.rain24)
control=["temp5","hot","cold","wind5","wind_ext"]
wet=["wet_r01","wet_r13","wet_r36","wet_r624"]
dose=["log_r01","log_r13","log_r36","log_r624"]
import ast
out={"models":{},"note":"Spatial HAC sensitivity using grid aggregated conditional scores and Bartlett distance kernel. Grid cluster is reference. Normal asymptotic intervals for HAC, not exact finite-sample inference."}
for period in ("all","external"):
    for outcome in ("all","ksi_collision"):
        q=d.copy() if period=="all" else d[d.year.ne(2022)].copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
        cols=control+wet
        beta,bread,cov,G,grad,bygrid=fit_all(q,cols)
        keys=list(bygrid)
        coords=np.radians(np.array([ast.literal_eval(g) for g in keys],dtype=float))
        lat,lon=coords.T
        a=np.sin((lat[:,None]-lat[None,:])/2)**2+np.cos(lat[:,None])*np.cos(lat[None,:])*np.sin((lon[:,None]-lon[None,:])/2)**2
        dist=6371*2*np.arcsin(np.sqrt(np.clip(a,0,1)))
        scores=np.stack([bygrid[g] for g in keys])
        assert np.allclose(G/(G-1)*bread@scores.T@scores@bread,cov)
        models={}
        from scipy.stats import norm
        for radius in (0,50,100,200):
            W=np.eye(G) if radius==0 else np.maximum(1-dist/radius,0)
            V=G/(G-1)*bread@scores.T@W@scores@bread
            V=(V+V.T)/2
            eig=np.linalg.eigvalsh(V)
            # Do not silently repair indefinite covariance matrices.
            if eig.min() < -1e-10 or np.any(np.diag(V)<=0):
                models[str(radius)]={"valid":False,"min_eigenvalue":float(eig.min())}
                continue
            se=np.sqrt(np.diag(V))
            crit=student_t.ppf(.975,G-1) if radius==0 else norm.ppf(.975)
            p=2*(student_t.sf(abs(beta/se),G-1) if radius==0 else norm.sf(abs(beta/se)))
            adj=multipletests(p,method="holm")[1]
            models[str(radius)]={"valid":True,"min_eigenvalue":float(eig.min()),"mean_neighbors":float((W>0).sum(axis=1).mean()-1),"terms":{k:{"IRR":float(np.exp(beta[i])),"lo":float(np.exp(beta[i]-crit*se[i])),"hi":float(np.exp(beta[i]+crit*se[i])),"p":float(p[i]),"holm_p":float(adj[i])} for i,k in enumerate(cols)}}
        out["models"][period+":"+outcome]={"n":int(q["count"].sum()),"grids":G,"gradient":grad,"bandwidths_km":models}
Path("occurrence_o5_spatial_hac.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
