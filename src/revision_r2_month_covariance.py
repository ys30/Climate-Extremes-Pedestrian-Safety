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
geo=pd.read_csv("revision_coastal_grid_audit.csv")
assert len(geo)==200 and geo.grid.is_unique
d=d.merge(geo,on="grid",validate="many_to_one")
P=Path("v17_month");P.mkdir(exist_ok=True)
terms=[];contrasts=[];audit=[];support=[]
samples=[("all",d),("exclude2022",d[d.year.ne(2022)])]+[(str(y),d[d.year.eq(y)]) for y in range(2021,2026)]
for period,q0 in samples:
    subsets=[("all",q0)]
    if period in ["all","exclude2022"]:
        subsets += [("center_land",q0[q0.center_on_land]),("inland_10km",q0[q0.signed_coast_distance_km.ge(10)]),("inland_25km",q0[q0.signed_coast_distance_km.ge(25)]),("land_fraction_90",q0[q0.land_fraction_25km.ge(.9)])]
    for subset,q1 in subsets:
        for outcome in ["all","ksi_collision"]:
            q=q1.copy()
            if outcome=="ksi_collision":q["count"]=q.ksi_count
            q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
            for n,z in q.groupby("rain_class",observed=False):
                support.append(dict(period=period,subset=subset,outcome=outcome,intensity=str(n),hours=len(z),events=int(z["count"].sum()),grids=int(z.grid.nunique())))
            chosen=["M3_future","category_future"]
            if subset=="all":chosen+=["M2_disjoint","M0_prior","M5_dose"]
            for spec in chosen:
                cols=specs[spec]
                meta=dict(period=period,subset=subset,outcome=outcome,spec=spec,events=int(q["count"].sum()),hours=len(q),strata=int(q.stratum.nunique()))
                if (q[cols].nunique()<2).any():
                    audit.append(dict(meta,status="insufficient_support"));continue
                try:beta,bread,cov,G,grad,row,exact_scores,condition=fit_all(q,cols)
                except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
                    audit.append(dict(meta,status="fit_failed",reason=str(exc)));continue
                # Aggregate complete conditional stratum scores first.
                scores=pd.DataFrame(row,columns=cols)
                scores["stratum"]=q.stratum.to_numpy()
                allocated=scores.groupby("stratum",sort=False)[cols].sum()
                # fit_all uses the same sort=False group order. Verify group identity explicitly.
                order=list(q.groupby("stratum",sort=False).indices)
                assert list(allocated.index)==order
                keys=q.drop_duplicates("stratum").set_index("stratum").loc[order]
                ss=pd.DataFrame(exact_scores,index=order,columns=cols)
                mg,ng=meat(ss.to_numpy(),[keys.grid])
                mm,nm=meat(ss.to_numpy(),[keys.month_cluster])
                mi,ni=meat(ss.to_numpy(),[keys.grid,keys.month_cluster])
                grid_check=bread@mg@bread
                abs_error=float(np.max(np.abs(cov-grid_check)))
                relative_error=float(np.linalg.norm(cov-grid_check)/max(np.linalg.norm(cov),1e-30))
                score_error=float(np.max(np.abs(allocated.to_numpy()-exact_scores)))
                diag=dict(meta,information_condition=float(condition),grid_cov_abs_error=abs_error,grid_cov_relative_error=relative_error,max_stratum_score_error=score_error)
                print(json.dumps(diag),flush=True)
                # Use exact whole-stratum scores, not allocated hourly scores, for month and grid.
                # Quarantine a fit if information conditioning or exact-grid agreement is inadequate.
                if not np.isfinite(condition) or condition>1e12 or relative_error>1e-7 or score_error>1e-7:
                    audit.append(dict(diag,status="numerically_unstable"))
                    continue
                cov=grid_check
                meta.update(diag)
                variants=[("grid",cov,ng-1),("month",bread@mm@bread,nm-1),("grid_month",bread@(mg+mm-mi)@bread,min(ng,nm)-1)]
                for label in ["date","week"]:
                    mt,nt=meat(row,[q[label]])
                    mix,nix=meat(row,[q.grid,q[label]])
                    variants.append(("grid_"+label,bread@(mg+mt-mix)@bread,min(ng,nt)-1))
                for label,V,df in variants:
                    V=(V+V.T)/2
                    eig=float(np.linalg.eigvalsh(V).min())
                    rank=int(np.linalg.matrix_rank(V))
                    valid=bool(eig>=-1e-10 and (np.diag(V)>0).all())
                    rec=dict(meta,covariance=label,valid=valid,df=df,months=nm,grids=ng,rank=rank,parameters=len(cols),min_eigenvalue=eig,gradient=grad)
                    audit.append(dict(rec,status="fitted"))
                    if not valid:continue
                    se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df)
                    p=2*student_t.sf(abs(beta/se),df)
                    adj=multipletests(p,method="holm")[1]
                    for k,n in enumerate(cols):
                        terms.append(dict(rec,term=n,IRR=float(np.exp(beta[k])),lo=float(np.exp(beta[k]-crit*se[k])),hi=float(np.exp(beta[k]+crit*se[k])),p=float(p[k]),holm_p=float(adj[k])))
                    pairs=[]
                    if spec=="M3_future":
                        pairs=[("prior_vs_future","wet_prior","wet_future"),("same_vs_future","wet_same","wet_future"),("same_vs_prior","wet_same","wet_prior")]
                    if spec=="category_future":
                        pairs=[("same_vs_future_"+n,"rain_"+n,"future_"+n) for n in names[1:]]
                    temp=[]
                    for name,a,b in pairs:
                        v=np.zeros(len(cols));v[cols.index(a)]=1;v[cols.index(b)]=-1
                        variance=float(v@V@v)
                        if variance<=0:continue
                        est=float(v@beta);s=math.sqrt(variance)
                        temp.append(dict(rec,contrast=name,ratio=float(np.exp(est)),lo=float(np.exp(est-crit*s)),hi=float(np.exp(est+crit*s)),p=float(2*student_t.sf(abs(est/s),df))))
                    if temp:
                        adj=multipletests([t["p"] for t in temp],method="holm")[1]
                        for t,p0 in zip(temp,adj):contrasts.append(dict(t,holm_p=float(p0),contrast_family=len(temp)))
for name,z in [("terms",terms),("contrasts",contrasts),("audit",audit),("support",support)]:
    pd.DataFrame(z).to_csv(P/(name+".csv"),index=False)
a=pd.DataFrame(audit)
print(a.groupby("status").size().to_string())
print(a[a.status.eq("fitted")].groupby(["covariance","valid"]).size().to_string())
print(a[a.status.ne("fitted")].to_string(index=False))
b=pd.DataFrame(terms)
print(b.query("period in ['all','exclude2022'] and subset=='all' and outcome=='all' and covariance=='month' and spec in ['M3_future','category_future'] and term in ['wet_same','wet_prior','wet_future','rain_trace_light','rain_light','rain_moderate','rain_strong','rain_heavy']").to_string(index=False))
print(pd.DataFrame(contrasts).query("period in ['all','exclude2022'] and subset=='all' and outcome=='all' and covariance=='month' and spec=='M3_future'").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],notes=["Month clusters use local calendar month, contain complete strata; grid-month intersection is a whole-stratum grouping.","Month primary covariance uses G/(G-1), t(G-1); grid-month uses minimum cluster count minus one.","Rank-deficient covariance is flagged; marginal contrasts may remain estimable but no full-rank joint Wald is claimed.","Date/week score allocation remains sensitivity only. Month clustering does not cover dependence across months.","All valid bins and support reported; no selection based on significance.","Prior versus future compares symmetric hourly windows around the containing-hour midpoint, not equal distance for every event minute."] ),indent=2))
