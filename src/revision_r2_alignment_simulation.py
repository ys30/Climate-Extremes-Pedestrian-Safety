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

# Local month, not UTC month: the matching strata are defined in Europe/London.
d["month_cluster"]=pd.to_datetime(d.utc_hour,utc=True).dt.tz_convert("Europe/London").dt.strftime("%Y-%m")
assert d.groupby("stratum").month_cluster.nunique().eq(1).all()
assert d.groupby("stratum").grid.nunique().eq(1).all()
assert d.month_cluster.nunique()==60

# Expected-count experiments conditional on frozen matched strata.
# Synthetic outcomes are deterministic conditional means, not observed collisions.
# Avoid using police proxy agreement as a calibrated meteorological error rate.
P=Path("v175_sim");P.mkdir(exist_ok=True)
rows=[];dependence=[]
for period in ["all","exclude2022"]:
    q=d.copy() if period=="all" else d[d.year.ne(2022)].copy()
    q=q.reset_index(drop=True)
    q["true_wet"]=(q.rain_same>=.5-1e-9).astype(float)
    q["trace"]=(q.rain_same.ge(.1-1e-9)&q.rain_same.lt(.5-1e-9)).astype(float)
    q["prior_wet"]=(q.rain1>=.5-1e-9).astype(float)
    q["future_wet"]=(q.rain_future>=.5-1e-9).astype(float)
    for label,raw in [("prior",q.rain1),("future",q.rain_future)]:
        dependence.append(dict(period=period,window=label,pearson_mm=float(q.rain_same.corr(raw)),pearson_binary_05=float(q.true_wet.corr((raw>=.5-1e-9).astype(int)))))
    # Prespecified hypothetical same-hour signal with no causal time-direction claim.
    # Trace risk varies by scenario, and historical/future totals are observed predictors.
    # Condition on each stratum's observed total only to preserve design and support.
    groups=q.groupby("stratum",sort=False).indices
    ids=np.empty(len(q),dtype=int)
    for ix,idx in enumerate(groups.values()):ids[idx]=ix
    totals=np.bincount(ids,weights=q["count"])
    true_n=float(totals.sum())
    # Fit a single coefficient to the expected conditional outcome using root finding.
    from scipy.optimize import brentq
    def fit_binary(x,y):
        x=np.asarray(x,dtype=float)
        wet=np.bincount(ids,weights=x)
        n=np.bincount(ids)
        target=float(np.dot(x,y))
        def score(b):
            v=np.exp(b)
            return target-np.sum(totals*wet*v/(n-wet+wet*v))
        b=brentq(score,-10,10,xtol=1e-12)
        return float(np.exp(b))
    for rr in [1.1,1.3,1.5]:
        for trace_rr in [1.,1.05,1.1]:
            eta=np.log(rr)*q.true_wet+np.log(trace_rr)*q.trace
            w=np.exp(eta.to_numpy())
            y=totals[ids]*w/np.bincount(ids,weights=w)[ids]
            assert np.isclose(y.sum(),true_n)
            for label,x in [("aligned_05",q.true_wet),("aligned_01",q.wet_same),("prior_05",q.prior_wet),("future_05",q.future_wet),("prior_01",q.wet_prior),("future_01",q.wet_future)]:
                est=fit_binary(x,y)
                rows.append(dict(period=period,true_IRR=rr,trace_IRR=trace_rr,scenario=label,replicate=-1,estimated_IRR=est,log_ratio_to_true=float(np.log(est)/np.log(rr)),expected_events=true_n))
            # Hypothetical nondifferential binary misclassification, independent of outcome
            # conditional on true wet status. Fixed seeds and specified error grid.
            # Monte Carlo varies classification only, not synthetic outcome sampling.
            for fp,fn in [(0.,0.),(.05,.05),(.10,.10),(.20,.10),(.10,.20)]:
                for rep in range(20):
                    rng=np.random.default_rng(170500+rep)
                    u=rng.random(len(q))
                    x=np.where(q.true_wet.to_numpy()==1,u>=fn,u<fp).astype(int)
                    est=fit_binary(x,y)
                    rows.append(dict(period=period,true_IRR=rr,trace_IRR=trace_rr,scenario=f"misclass_fp{fp:.2f}_fn{fn:.2f}",replicate=rep,estimated_IRR=est,log_ratio_to_true=float(np.log(est)/np.log(rr)),expected_events=true_n))
            if trace_rr==1:
                aligned=fit_binary(q.true_wet,y)
                assert abs(aligned-rr)<1e-8,(aligned,rr)
# Separate stylized equal-variance continuous log-exposure model:
# classical correlated proxy with same variance, no confounding, log-linear conditional mean,
# jointly Gaussian true and proxy X. Marginal slope beta*rho exactly under these assumptions.
analytic=[]
for rho in [0,.25,.5,.76,.9,1.]:
    for rr in [1.1,1.3,1.5]:
        analytic.append(dict(correlation=rho,true_IRR=rr,proxy_IRR=float(rr**rho),retained_log_effect=rho))
z=pd.DataFrame(rows)
z.to_csv(P/"experiments.csv",index=False)
pd.DataFrame(dependence).to_csv(P/"observed_dependence.csv",index=False)
pd.DataFrame(analytic).to_csv(P/"gaussian_analytic.csv",index=False)
s=z.groupby(["period","true_IRR","trace_IRR","scenario"],as_index=False).agg(mean_IRR=("estimated_IRR","mean"),min_IRR=("estimated_IRR","min"),max_IRR=("estimated_IRR","max"),mean_log_ratio=("log_ratio_to_true","mean"),replicates=("estimated_IRR","size"))
s.to_csv(P/"summary.csv",index=False)
print(pd.DataFrame(dependence).to_string(index=False))
print(s.query("period=='all' and true_IRR==1.3 and trace_IRR==1.0").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],notes=["Synthetic expected-count experiment, not a causal estimate or new observed-outcome regression.","Hypothetical true containing-hour >=0.5 mm effect; trace has separately specified rate ratio. Reference fit ignores other weather terms by construction.","Observed matched panel and stratum totals preserve exposure dependence and design; selection of event-containing strata limits generalization.","No outcome sampling; random error experiment varies binary classification only. Min/max are Monte Carlo ranges, not confidence intervals.","False positive and negative rates are hypothetical and not inferred from police reports.","Gaussian proxy formula requires equal variances, jointly normal covariates, log-linear outcome mean and no confounding; 0.76 is an illustrative value, not a universal attenuation factor."]),indent=2))
