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
    return beta,bread,cov,G,grad,row_scores,score,np.linalg.cond(info)

def meat(scores,keys):
    q=pd.DataFrame(scores)
    for i,key in enumerate(keys):q["group"+str(i)]=np.asarray(key)
    sums=q.groupby(["group"+str(i) for i in range(len(keys))],sort=False).sum().to_numpy()
    n=len(sums)
    assert n>1
    return (n/(n-1))*(sums.T@sums),n


P=Path("ea_regression");P.mkdir(exist_ok=True)
panel=Path("panel/revision_timing_full.csv.gz")
pm=json.loads(Path("panel/revision_timing_full_manifest.json").read_text())
am=json.loads(Path("agreement/manifest.json").read_text())
matched=Path("agreement/matched_panel.csv.gz")
assert hashlib.sha256(panel.read_bytes()).hexdigest()==pm["panel_sha256"]==am["panel_sha256"]
assert hashlib.sha256(matched.read_bytes()).hexdigest()==am["matched_sha256"]
d=pd.read_csv(panel);d=d[d.year.eq(2024)].copy()
a=pd.read_csv(matched)
assert d["count"].sum()==16657 and d.ksi_count.sum()==5176
def prepare(q):
    q=q.copy()
    q["month_cluster"]=pd.to_datetime(q.utc_hour,utc=True).dt.tz_convert("Europe/London").dt.strftime("%Y-%m")
    for n,v in {"prior":q.rain1,"r13":q.rain3-q.rain1,"r36":q.rain6-q.rain3,"r624":q.rain24-q.rain6,"future":q.rain_future}.items():
        assert v.notna().all() and v.min()>=-1e-8
        q["wet_"+n]=v.ge(.1-1e-9).astype(int)
    assert q.groupby("stratum").month_cluster.nunique().eq(1).all()
    assert q.groupby("stratum").grid.nunique().eq(1).all()
    return q
d=prepare(d);a=prepare(a)
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624","wet_future"]
terms=[];audit=[];contrasts=[];support=[]
def run(q,source,threshold,meta):
    q=q.copy()
    q["wet_same"]=q[source].ge(threshold-1e-9).astype(int)
    cols=controls+["wet_same"]
    assert q[source].notna().all()
    info=dict(meta,source=source,threshold=threshold,events=int(q["count"].sum()),hours=len(q),strata=q.stratum.nunique(),grids=q.grid.nunique())
    support.append(dict(info,wet_hours=int(q.wet_same.sum()),wet_events=int(q.loc[q.wet_same.eq(1),"count"].sum())))
    try:
        assert q[cols].nunique().ge(2).all()
        beta,bread,cov,G,grad,row,score,cond=fit_all(q,cols)
        assert np.isfinite(cond) and cond<=1e12
        ids=list(q.groupby("stratum",sort=False).indices)
        keys=q.drop_duplicates("stratum").set_index("stratum").loc[ids]
        ss=pd.DataFrame(row,columns=cols).assign(stratum=q.stratum.to_numpy()).groupby("stratum",sort=False).sum()
        assert list(ss.index)==ids and np.max(np.abs(ss.to_numpy()-score))<1e-7
        mg,ng=meat(score,[keys.grid])
        assert np.linalg.norm(cov-bread@mg@bread)/max(np.linalg.norm(cov),1e-30)<1e-7
    except (AssertionError,ValueError,np.linalg.LinAlgError) as exc:
        audit.append(dict(info,status="fit_failed",reason=str(exc)));return None
    for method in ["month","grid"]:
        key=keys.month_cluster if method=="month" else keys.grid
        M,G=meat(score,[key]);V=bread@M@bread;V=(V+V.T)/2
        valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
        audit.append(dict(info,status="fitted",covariance=method,valid=valid,clusters=G,condition=float(cond),rank=int(np.linalg.matrix_rank(V))))
        if not valid:continue
        se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,G-1);p=2*student_t.sf(abs(beta/se),G-1);holm=multipletests(p,method="holm")[1]
        for i,n in enumerate(cols):
            terms.append(dict(info,covariance=method,clusters=G,term=n,IRR=np.exp(beta[i]),lo=np.exp(beta[i]-crit*se[i]),hi=np.exp(beta[i]+crit*se[i]),p=p[i],holm_p=holm[i]))
    return beta,bread,score,keys
def pair(x,y,meta):
    if x is None or y is None:return
    bx,Bx,sx,kx=x;by,By,sy,ky=y
    assert kx.index.equals(ky.index)
    # Difference between same-sample fitted log-IRRs, accounting for shared stratum scores.
    influence=(sy@By.T)[:,-1]-(sx@Bx.T)[:,-1]
    delta=by[-1]-bx[-1]
    for method in ["month","grid"]:
        M,G=meat(influence[:,None],[kx.month_cluster if method=="month" else kx.grid])
        v=float(M[0,0])
        if not np.isfinite(v) or v<=0:continue
        se=np.sqrt(v);crit=student_t.ppf(.975,G-1)
        contrasts.append(dict(meta,covariance=method,clusters=G,ratio=np.exp(delta),lo=np.exp(delta-crit*se),hi=np.exp(delta+crit*se),p=2*student_t.sf(abs(delta/se),G-1)))
for outcome in ["all","ksi_collision"]:
    for threshold in [.1,.2,.5,1.]:
        q=d.copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
        run(q,"rain_same",threshold,dict(radius=0,outcome=outcome,sample="S0"))
        for radius in [10,20,30]:
            q=a[a.radius.eq(radius)&a.complete_stratum].copy()
            assert q.gauge_shift_0.notna().all()
            assert not q.duplicated(["grid","utc_hour"]).any()
            if outcome=="ksi_collision":q["count"]=q.ksi_count
            q=q[q.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
            if outcome=="all":assert q["count"].sum()=={10:5491,20:6613,30:6630}[radius]
            meta=dict(radius=radius,outcome=outcome,threshold=threshold)
            x=run(q,"rain_same",threshold,dict(radius=radius,outcome=outcome,sample="S1"))
            y=run(q,"gauge_shift_0",threshold,dict(radius=radius,outcome=outcome,sample="S2"))
            pair(x,y,meta)
for n,rows in [("terms",terms),("audit",audit),("support",support),("paired_contrasts",contrasts)]:
    pd.DataFrame(rows).to_csv(P/(n+".csv"),index=False)
z=pd.DataFrame(terms)
print("FIT AUDIT");print(pd.DataFrame(audit).groupby(["status","covariance","valid"],dropna=False).size().to_string())
print("PRIMARY 20KM");print(z.query("radius in [0,20] and covariance=='month' and term=='wet_same'").to_string(index=False))
print("PAIRED SOURCE CONTRASTS");print(pd.DataFrame(contrasts).query("radius==20").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=pm["panel_sha256"],matched_sha256=am["matched_sha256"],notes=["2024 only; EA end-labelled quarter assumption inherited, not independently confirmed.","S0 full ERA5; S1 restricted ERA5; S2 identical S1 sample replacing containing-hour indicator only. Other historical and future controls remain ERA5 and fixed at 0.1 mm.","Threshold sensitivity applies to containing hour only; it is not identical to previous joint same/future threshold sensitivity.","Whole-stratum month (12 clusters, t11) primary, grid sensitivity. Month covariance may be rank-deficient with 11 coefficients; individual intervals reported, no omnibus full-rank test.","Holm within model coefficient family; paired source differences exploratory unadjusted across thresholds/radii/outcomes. Not a causal or equivalence test. No missing values coded as zero."] ),indent=2))
