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

P=Path("v172_models");P.mkdir(exist_ok=True)
link=Path("v172_link")
p=link/"linked_events.csv.gz"
lm=json.loads((link/"manifest.json").read_text())
assert lm["panel_sha256"]==m["panel_sha256"]
assert hashlib.sha256(p.read_bytes()).hexdigest()==lm["linked_sha256"]
e=pd.read_csv(p)
assert len(e)==82037 and e.any_ksi.sum()==25529
assert e.minute.between(0,59).all()
keys=["grid","utc_hour","stratum"]
z=e.groupby(keys).size().rename("linked").reset_index()
a=d.merge(z,on=keys,how="left",validate="one_to_one")
assert a["count"].eq(a.linked.fillna(0)).all()
base=d.drop(columns=["count","ksi_count"])
terms=[];audit=[];contrasts=[]
def fit(q,cols,meta):
    try:beta,bread,cov,G,grad,row,score,condition=fit_all(q,cols)
    except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
        audit.append(dict(meta,status="fit_failed",reason=str(exc)));return
    if not np.isfinite(condition) or condition>1e12:
        audit.append(dict(meta,status="unstable",condition=float(condition)));return
    order=list(q.groupby("stratum",sort=False).indices)
    k=q.drop_duplicates("stratum").set_index("stratum").loc[order]
    assert q.groupby("stratum").month_cluster.nunique().eq(1).all()
    mm,nm=meat(score,[k.month_cluster])
    for label,V,df in [("month",bread@mm@bread,nm-1),("grid",cov,G-1)]:
        V=(V+V.T)/2
        valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
        rec=dict(meta,covariance=label,valid=valid,months=nm,grids=G,events=int(q["count"].sum()),hours=len(q),strata=q.stratum.nunique(),condition=float(condition),gradient=grad)
        audit.append(dict(rec,status="fitted"))
        if not valid:continue
        se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df)
        p=2*student_t.sf(abs(beta/se),df);adj=multipletests(p,method="holm")[1]
        for i,n in enumerate(cols):terms.append(dict(rec,term=n,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])))
        pairs=[]
        if "wet_same_x_late" in cols:pairs=[("late_vs_early","wet_same_x_late",None)]
        if "log_pre60" in cols:pairs=[("pre60_vs_post60","log_pre60","log_post60")]
        for label,a,b in pairs:
            c=np.zeros(len(cols));c[cols.index(a)]=1
            if b:c[cols.index(b)]=-1
            est=float(c@beta);s=float(np.sqrt(c@V@c))
            contrasts.append(dict(rec,contrast=label,ratio=float(np.exp(est)),lo=float(np.exp(est-crit*s)),hi=float(np.exp(est+crit*s)),p=float(2*student_t.sf(abs(est/s),df))))
for period in ["all","exclude2022"]:
    b0=base if period=="all" else base[base.year.ne(2022)]
    e0=e if period=="all" else e[e.year.ne(2022)]
    for exclusion in ["none","exclude_0_30"]:
        ev=e0 if exclusion=="none" else e0[~e0.minute.isin([0,30])]
        for outcome in ["all","ksi_collision"]:
            v=ev if outcome=="all" else ev[ev.any_ksi.eq(1)]
            # Split each original matched stratum into minute-position strata.
            # Every comparison hour receives the same exact minute as its case(s).
            for mode in ["half","minute"]:
                t=v.copy();t["position"]=t.minute//30 if mode=="half" else t.minute
                counts=t.groupby(keys+["position"]).size().rename("count").reset_index()
                strata=counts[["stratum","position"]].drop_duplicates()
                q=b0.merge(strata,on="stratum",validate="many_to_many").merge(counts,on=keys+["position"],how="left",validate="one_to_one")
                q["count"]=q["count"].fillna(0).astype(int)
                assert q["count"].sum()==len(v)
                q["stratum"]=q.stratum+"|"+q.position.astype(str)
                assert not q.duplicated(["stratum","utc_hour"]).any()
                meta=dict(period=period,exclusion=exclusion,outcome=outcome,mode=mode)
                if mode=="half":
                    q["wet_same_x_late"]=q.wet_same*q.position
                    # Interaction model permits all slopes to vary by half, retaining joint covariance.
                    cols=specs["M3_future"].copy()
                    for name in cols:q[name+"_x_late"]=q[name]*q.position
                    fit(q,cols+[n+"_x_late" for n in cols],dict(meta,spec="half_interaction"))
                    for half in [0,1]:
                        fit(q[q.position.eq(half)].reset_index(drop=True),cols,dict(meta,spec="half_"+str(half)))
                else:
                    f=q.position/60.
                    pre=(1-f)*q.rain1+f*q.rain_same
                    post=(1-f)*q.rain_same+f*q.rain_future
                    q["log_pre60"]=np.log1p(pre);q["log_post60"]=np.log1p(post)
                    q["wet_pre60"]=(pre>=.1-1e-9).astype(int)
                    q["wet_post60"]=(post>=.1-1e-9).astype(int)
                    # Equal-duration approximations, not observed minute rainfall.
                    cols=controls+["wet_r13","wet_r36","wet_r624"]
                    fit(q,cols+["log_pre60","log_post60"],dict(meta,spec="interpolated_log"))
                    fit(q,cols+["wet_pre60","wet_post60"],dict(meta,spec="interpolated_binary"))
                del q
for name,data in [("terms",terms),("audit",audit),("contrasts",contrasts)]:pd.DataFrame(data).to_csv(P/(name+".csv"),index=False)
print(pd.DataFrame(contrasts).to_string(index=False))
print(pd.DataFrame(terms).query("covariance=='month' and outcome=='all' and exclusion=='none' and term in ['wet_same','wet_same_x_late','log_pre60','log_post60','wet_pre60','wet_post60']").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],linked_sha256=lm["linked_sha256"],notes=["Exact-minute strata assign the same minute to all comparison hours; half-hour models use equal half-hour positions.","Interpolation assumes uniform within-hour precipitation; not observed pre-event rainfall. Historical 1–3 h etc remain hour anchored and are not fully shifted.","Half interaction uses all weather slope interactions, so comparison accounts for shared month clusters.","Heaping sensitivity excludes minute 0 and 30 cases and reconditions on retained strata.","Holm within coefficient family; individual direct contrasts exploratory and unadjusted."]),indent=2))
