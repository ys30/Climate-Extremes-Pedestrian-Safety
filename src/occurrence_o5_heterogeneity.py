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
    return beta,bread,cov,G,grad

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
out={"models":{},"note":"Exploratory five-year heterogeneity tests; year-specific matched strata, grid-cluster covariance across years. 2022 reference. Wald tests of interaction coefficients, not comparisons of significance."}
for outcome in ("all","ksi_collision"):
    q=d.copy()
    if outcome=="ksi_collision":q["count"]=q.ksi_count
    q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
    main=control+wet
    cols=main.copy()
    # Allow all climate coefficients to vary by year to avoid imposing common nuisance slopes.
    for year in (2021,2023,2024,2025):
        for k in main:
            key=f"{k}_y{year}"
            q[key]=q[k]*q.year.eq(year)
            cols.append(key)
    beta,bread,cov,G,grad=fit_all(q,cols)
    assert np.isfinite(cov).all()
    terms={}; tests={}
    for k in main:
        idx=[cols.index(f"{k}_y{y}") for y in (2021,2023,2024,2025)]
        b=beta[idx]; V=cov[np.ix_(idx,idx)]
        stat=float(b@np.linalg.solve(V,b))
        tests[k]={"wald":stat,"df":4,"p":float(chi2.sf(stat,4))}
        for y in (2021,2022,2023,2024,2025):
            a=np.zeros(len(cols));a[cols.index(k)]=1
            if y!=2022:a[cols.index(f"{k}_y{y}")]=1
            est=float(a@beta);se=float(np.sqrt(a@cov@a));crit=student_t.ppf(.975,G-1)
            terms[f"{k}:{y}"]={"IRR":math.exp(est),"lo":math.exp(est-crit*se),"hi":math.exp(est+crit*se)}
    for k,p in zip(main,multipletests([tests[k]["p"] for k in main],method="holm")[1]):tests[k]["holm_p"]=float(p)
    for k,p in zip(wet,multipletests([tests[k]["p"] for k in wet],method="holm")[1]):tests[k]["holm_rain_p"]=float(p)
    out["models"][outcome]={"n":int(q["count"].sum()),"grids":G,"normalized_score_max":grad,"heterogeneity":tests,"annual_terms":terms}
Path("occurrence_o5_heterogeneity.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
