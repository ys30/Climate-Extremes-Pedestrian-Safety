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
for year in (2021,2022,2023):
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
assert d.groupby("year")["count"].sum().to_dict()=={2021:14450,2022:17011,2023:16705}
assert d["count"].sum()==48166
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
from patsy import dmatrix
out={"models":{},"note":"Exploratory wind nonlinearity in O4 frozen panels. Natural cubic spline, 4 df, with fixed pooled knots. Contrast to 3 m/s; grid-cluster covariance. No walking exposure denominator."}
d["wind_ms"]=d.wind5*5
lo=float(d.wind_ms.min());hi=float(d.wind_ms.max())
knots=np.quantile(d.wind_ms,[.25,.5,.75]).tolist()
assert lo<knots[0]<knots[1]<knots[2]<hi
design=dmatrix("cr(w, knots=knots, lower_bound=lo, upper_bound=hi, constraints='center') - 1",{"w":d.wind_ms,"knots":knots,"lo":lo,"hi":hi})
from patsy import build_design_matrices
basis=np.asarray(design)
assert basis.shape[1]==4
names=[f"ws{i}" for i in range(4)]
d[names]=basis
# Shared reference and knots for annual/outcome comparisons; restrict displayed contrasts to common support.
points=[v for v in [1,3,5,7,9,11,13] if lo<=v<=hi]
assert 3 in points
B=np.asarray(build_design_matrices([design.design_info],{"w":points,"knots":knots,"lo":lo,"hi":hi})[0])
ref=B[points.index(3)]
out["knots_ms"]=knots
for period in ("all","external"):
    for outcome in ("all","ksi_collision"):
        q=d.copy() if period=="all" else d[d.year.ne(2022)].copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
        cols=["temp5","hot","cold"]+wet+names
        beta,bread,cov,G,grad=fit_all(q,cols)
        b=beta[-4:];V=cov[-4:,-4:]
        # Test departure from linearity: the linear slope spans one direction of the spline basis.
        # Construct three independent contrasts orthogonal to that direction.
        z=d.wind_ms.to_numpy()-d.wind_ms.mean()
        direction=np.linalg.lstsq(basis,z,rcond=None)[0]
        assert np.max(np.abs(basis@direction-z))<1e-6
        _,_,vh=np.linalg.svd(direction.reshape(1,-1),full_matrices=True)
        R=vh[1:];rb=R@b;rv=R@V@R.T
        stat=float(rb@np.linalg.solve(rv,rb))
        curves={}
        for v,row in zip(points,B):
            a=row-ref;est=float(a@b);se=float(np.sqrt(max(0,a@V@a)));crit=student_t.ppf(.975,G-1)
            curves[str(v)]={"IRR":math.exp(est),"lo":math.exp(est-crit*se),"hi":math.exp(est+crit*se),"hours_within_1ms":int((abs(q.wind_ms-v)<=1).sum())}
        out["models"][period+":"+outcome]={"n":int(q["count"].sum()),"grids":G,"nonlinear_p":float(chi2.sf(stat,3)),"normalized_score_max":grad,"curve":curves}
for k,p in zip(out["models"],multipletests([v["nonlinear_p"] for v in out["models"].values()],method="holm")[1]):out["models"][k]["holm_nonlinear_p"]=float(p)
Path("occurrence_o4_wind_spline.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out,indent=2,allow_nan=False))
