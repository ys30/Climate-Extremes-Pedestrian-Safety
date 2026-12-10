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



P=Path("r3_ea_joint");P.mkdir(exist_ok=True)
A=Path("quarters")
dirs=sorted(A.glob("revision-r3-ea-quarters-*"))
assert len(dirs)==4,dirs
audit0=pd.concat([pd.read_csv(x/"audit.csv") for x in dirs],ignore_index=True)
assert len(audit0)==88 and audit0.station.is_unique and audit0.max_abs_difference.fillna(0).lt(1e-8).all()
h=pd.concat([pd.read_csv(x/"dual_hourly.csv.gz") for x in dirs],ignore_index=True)
assert not h.duplicated(["station","utc_hour"]).any()
assert set(h.station)==set(audit0.station)
h["utc_hour"]=pd.to_datetime(h.utc_hour,utc=True)
for mode in ["end","start"]:
    assert h[mode].dropna().ge(0).all() and np.isfinite(h[mode].dropna()).all()
matched=Path("agreement/matched_panel.csv.gz")
am=json.loads(Path("agreement/manifest.json").read_text())
assert hashlib.sha256(matched.read_bytes()).hexdigest()==am["matched_sha256"]
q=pd.read_csv(matched).query("radius==20").copy()
assert q.grid.nunique()==94 and q.station.nunique()==88 and not q.duplicated(["grid","utc_hour"]).any()
q["utc_hour"]=pd.to_datetime(q.utc_hour,utc=True)
q["month_cluster"]=q.utc_hour.dt.tz_convert("Europe/London").dt.strftime("%Y-%m")
for window,offset in [("prior",-1),("same",0),("future",1)]:
    tmp=h.copy()
    tmp["utc_hour"]=tmp.utc_hour-pd.Timedelta(hours=offset)
    q=q.merge(tmp.rename(columns={m:m+"_"+window for m in ["end","start"]}),on=["station","utc_hour"],how="left",validate="many_to_one")
assert q.end_same.isna().equals(q.gauge_shift_0.isna())
assert (q.end_same-q.gauge_shift_0).abs().max()<1e-8
q["a2_complete"]=q.groupby("stratum")[["end_same","start_same"]].transform(lambda x:x.notna().all()).all(axis=1)
allg=[m+"_"+w for m in ["end","start"] for w in ["prior","same","future"]]
q["a3_complete"]=q.groupby("stratum")[allg].transform(lambda x:x.notna().all()).all(axis=1)
assert (q.a3_complete<=q.a2_complete).all()
assert q.groupby("stratum").month_cluster.nunique().eq(1).all()
for n,v in {"prior":q.rain1,"r13":q.rain3-q.rain1,"r36":q.rain6-q.rain3,"r624":q.rain24-q.rain6,"future":q.rain_future}.items():
    assert v.notna().all() and v.min()>=-1e-8
    q["wet_"+n]=v.ge(.1-1e-9).astype(int)
cols=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624","wet_future","wet_same"]

P=Path("r4_bootstrap");P.mkdir(exist_ok=True)
rng=np.random.default_rng(20261210)
weights=rng.choice(np.array([-np.sqrt(1.5),-1.,-np.sqrt(.5),np.sqrt(.5),1.,np.sqrt(1.5)]),size=(9999,12))
rows=[];audit=[]
def infer(d,u,meta):
    assert len(u)==12 and np.isfinite(u).all()
    u=u-u.mean()
    se=np.sqrt(12/11*np.sum(u*u))
    assert se>0
    draws=weights*u
    num=draws.sum(axis=1)
    den=np.sqrt(12/11*np.sum((draws-draws.mean(axis=1,keepdims=True))**2,axis=1))
    ok=den>0
    tstar=num[ok]/den[ok]
    p=(1+np.sum(abs(tstar)>=abs(d/se)))/(1+len(tstar))
    crit=np.quantile(abs(tstar),.95)
    rows.append(dict(meta,ratio=np.exp(d),se=se,lo=np.exp(d-crit*se),hi=np.exp(d+crit*se),p=p,draws=len(tstar),critical=crit))
for task,models in [("a2",["era","end_one","start_one"]),("a3",["era","end_one","start_one","end_three","start_three"])]:
    z=q[q[task+"_complete"]].copy().reset_index(drop=True)
    for threshold in [.1,.2,.5,1.]:
        fits={}
        for model in models:
            v=z.copy()
            mode=model.split("_")[0]
            v["wet_same"]=v["rain_same" if model=="era" else mode+"_same"].ge(threshold-1e-9).astype(int)
            if model.endswith("_three"):
                for w in ["prior","future"]:v["wet_"+w]=v[mode+"_"+w].ge(.1-1e-9).astype(int)
            b,B,V,G,grad,row,score,cond=fit_all(v,cols)
            ids=list(v.groupby("stratum",sort=False).indices)
            keys=v.drop_duplicates("stratum").set_index("stratum").loc[ids]
            i=cols.index("wet_same")
            u=pd.DataFrame({"month":keys.month_cluster.to_numpy(),"u":(score@B.T)[:,i]}).groupby("month").u.sum().sort_index()
            assert len(u)==12
            fits[model]=(b[i],u)
            infer(b[i],u.to_numpy(),dict(task=task,threshold=threshold,kind="marginal",contrast=model))
            audit.append(dict(task=task,threshold=threshold,model=model,gradient=grad,condition=cond,events=int(v["count"].sum()),hours=len(v)))
        for model in models[1:]:
            d,u=fits[model];d0,u0=fits["era"];assert u.index.equals(u0.index)
            infer(d-d0,(u-u0).to_numpy(),dict(task=task,threshold=threshold,kind="paired",contrast=model+"_vs_era"))
out=pd.DataFrame(rows)
out["holm_thresholds"]=out.groupby(["task","kind","contrast"]).p.transform(lambda x:multipletests(x,method="holm")[1])
out.to_csv(P/"bootstrap.csv",index=False);pd.DataFrame(audit).to_csv(P/"audit.csv",index=False)
print(out.to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(draws=9999,seed=20261210,notes=["Unrestricted centered cluster influence multiplier bootstrap-t, Webb six-point weights. Linearized conditional likelihood approximation; not restricted null refit or exact finite-cluster inference. Shared weights for paired source contrasts. Symmetric absolute-t quantile intervals, marginal not simultaneous. Holm across four thresholds within task/contrast/kind. All collisions only. Exploratory sensitivity, not replacement for primary month t inference."]),indent=2))
