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
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
names=["dry","trace_light","light","moderate","strong","heavy"]
for prefix,raw in [("rain",d.rain_same),("future",d.rain_future)]:
    z=pd.cut(raw,bins=bins,labels=names,right=False)
    assert z.notna().all()
    d[prefix+"_class"]=z
    for n in names[1:]:d[prefix+"_"+n]=(z==n).astype(int)
specs["category_future"]=controls+["wet_prior","wet_r13","wet_r36","wet_r624"]+["rain_"+n for n in names[1:]]+["future_"+n for n in names[1:]]

P=Path("v176_spec");P.mkdir(exist_ok=True)
from datetime import date,timedelta
from dateutil.easter import easter
local=pd.to_datetime(d.utc_hour,utc=True).dt.tz_convert("Europe/London")
holiday=set()
for y in range(2021,2026):
    holiday.update(date(y,12,i) for i in range(24,32))
    holiday.update(date(y,1,i) for i in (1,2))
    holiday.update(easter(y)+timedelta(days=i) for i in (-2,-1,0,1))
d["holiday"]=local.dt.date.isin(holiday)
d["early2021"]=(local.dt.year.eq(2021)&local.dt.month.le(7))
d["temp_C"]=5*d.temp5
geo=pd.read_csv("revision_coastal_grid_audit.csv")
assert len(geo)==200 and geo.grid.is_unique
d=d.merge(geo,on="grid",validate="many_to_one")
terms=[];audit=[]
for period in ["all","exclude2022"]:
    b=d if period=="all" else d[d.year.ne(2022)]
    subsets={
      "baseline":b,
      "exclude_common_holidays":b[~b.holiday],
      "exclude_Jan_Jul2021":b[~b.early2021],
      "combined_calendar":b[~b.holiday&~b.early2021],
      "exclude2021":b[b.year.ne(2021)],
      "temp_gt0":b[b.temp_C.gt(0)],
      "temp_gt2":b[b.temp_C.gt(2)],
      "temp_gt5":b[b.temp_C.gt(5)],
      "center_land":b[b.center_on_land],
      "inland10":b[b.signed_coast_distance_km.ge(10)],
      "inland25":b[b.signed_coast_distance_km.ge(25)],
      "land90":b[b.land_fraction_25km.ge(.9)]}
    for subset,q0 in subsets.items():
        for outcome in ["all","ksi_collision"]:
            q=q0.copy()
            if outcome=="ksi_collision":q["count"]=q.ksi_count
            q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
            models={"category_future":specs["category_future"]}
            for threshold in [.1,.2,.5,1.]:
                q["same_"+str(threshold)]=(q.rain_same>=threshold-1e-9).astype(int)
                q["future_"+str(threshold)]=(q.rain_future>=threshold-1e-9).astype(int)
                models["binary_"+str(threshold)]=controls+["wet_prior","wet_r13","wet_r36","wet_r624","same_"+str(threshold),"future_"+str(threshold)]
            for spec,cols in models.items():
                meta=dict(period=period,subset=subset,outcome=outcome,spec=spec,events=int(q["count"].sum()),hours=len(q),strata=q.stratum.nunique())
                try:
                    beta,bread,cov,G,grad,row,score,condition=fit_all(q,cols)
                except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
                    audit.append(dict(meta,status="fit_failed",reason=str(exc)));continue
                if not np.isfinite(condition) or condition>1e12:
                    audit.append(dict(meta,status="unstable",condition=float(condition)));continue
                order=list(q.groupby("stratum",sort=False).indices)
                k=q.drop_duplicates("stratum").set_index("stratum").loc[order]
                assert q.groupby("stratum").month_cluster.nunique().eq(1).all()
                mm,nm=meat(score,[k.month_cluster])
                for label,V,df in [("month",bread@mm@bread,nm-1),("grid",cov,G-1)]:
                    V=(V+V.T)/2
                    valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
                    rec=dict(meta,covariance=label,valid=valid,df=df,rank=int(np.linalg.matrix_rank(V)),condition=float(condition),gradient=grad)
                    audit.append(dict(rec,status="fitted"))
                    if not valid:continue
                    se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df)
                    p=2*student_t.sf(abs(beta/se),df);adj=multipletests(p,method="holm")[1]
                    for i,n in enumerate(cols):
                        terms.append(dict(rec,term=n,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])))
            print(period,subset,outcome,flush=True)
z=pd.DataFrame(terms);z.to_csv(P/"terms.csv",index=False)
pd.DataFrame(audit).to_csv(P/"audit.csv",index=False)
h=Path("results/occurrence_o5_verified.csv")
old=pd.read_csv(h)
t=old[(old.model=="all:all:dose")&(old.term=="log_r36")]
assert len(t)==1 and abs(t.iloc[0].IRR-.954923866786792)<1e-12
assert abs(t.iloc[0].holm_all_p-.006753908769930069)<1e-12
old.to_csv(P/"historical_o5_ledger.csv",index=False)
t.to_csv(P/"historical_T6_verified.csv",index=False)
# Keep each exposure estimand in its own curve; do not combine thresholds.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
focal_terms=["rain_"+n for n in names[1:]]
focus=z.loc[z.covariance.eq("month") & z.outcome.eq("all") & (z.term.str.startswith("same_") | z.term.isin(focal_terms))].copy()
assert not focus.empty
assert not focus.duplicated(["period","subset","outcome","spec","term"]).any()
focus.to_csv(P/"curve_data.csv",index=False)
for term,g in focus.groupby("term"):
    g=g.sort_values("IRR").reset_index(drop=True)
    fig,ax=plt.subplots(figsize=(9,4))
    x=np.arange(len(g))
    ax.errorbar(x,g.IRR,yerr=[g.IRR-g.lo,g.hi-g.IRR],fmt="none",ecolor="0.55",capsize=2)
    for flag in [False,True]:
        a=g[g.holm_p.lt(.05).eq(flag)]
        ax.scatter(a.index,a.IRR,facecolors="C0" if flag else "none",edgecolors="C0",s=25)
    ax.axhline(1,color="0.4",linestyle="--")
    ax.set_xticks(x,labels=[p+" / "+s for p,s in zip(g.period,g.subset)],rotation=75,fontsize=6)
    ax.set_ylabel("IRR (95% CI)")
    ax.set_title(term+" — whole-stratum month covariance")
    fig.tight_layout();fig.savefig(P/(term+".pdf"));plt.close(fig)
print(pd.DataFrame(audit).groupby(["status","covariance","valid"],dropna=False).size().to_string())
print(focus[(focus.period=="exclude2022")&focus.term.isin(["rain_moderate","rain_strong"])][["subset","term","IRR","lo","hi","holm_p"]].to_string(index=False))
print(t.to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],historical_csv_sha256=hashlib.sha256(h.read_bytes()).hexdigest(),planned_fits=240,notes=["Separate curves by exposure threshold/category; do not interpret as exchangeable estimands.","Whole-stratum month primary and grid sensitivity. Holm within model only, not across exploration.","Historical ledger covers O5 verified results only; additional earlier exploration records remain to be inventoried.","Calendar dates use common holiday proxies and Jan-July 2021 exclusion, not jurisdiction-specific school terms.","Temperature and coastal masks apply to case and comparison hours before reconditioning."]),indent=2))
