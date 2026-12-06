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


# Exploratory only: NOAA condition 3 interpretation is unresolved.
d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
d=d[d.year==2024].copy()
assert d["count"].sum()==16657
s=pd.read_csv("station_exploratory_matched.csv.gz")
assert not s.duplicated(["grid","utc_hour"]).any()
keys=["grid","utc_hour"]
s=s[keys+["station","distance_km","station_mm"]]
d=d.merge(s,on=keys,how="left",validate="one_to_one")
for n,a in {"same":d.rain_same,"prior":d.rain1,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6,"future":d.rain_future,"station":d.station_mm}.items():
    d["wet_"+n]=np.where(a.notna(),(a>=.1-1e-9).astype(float),np.nan)
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
d["date"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%Y-%m-%d")
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624","wet_future"]
out=[]; audit=[]
for outcome in ["all","ksi_collision"]:
    q=d.copy()
    if outcome=="ksi_collision":q["count"]=q.ksi_count
    q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
    def fit(sub,term,label,km):
        sub=sub.reset_index(drop=True);cols=controls+[term]
        if sub.empty or sub[term].nunique()<2 or sub.grid.nunique()<5:
            audit.append(dict(outcome=outcome,model=label,km=km,status="insufficient_support"));return
        beta,bread,cov,G,grad,scores=fit_all(sub,cols)
        mg,ng=meat(scores,[sub.grid])
        for c in ["grid","week","station"]:
            if c=="grid":V=cov;df=G-1
            elif c=="station":
                if sub.station.isna().any() or sub.station.nunique()<5:continue
                mt,nt=meat(scores,[sub.station]);V=bread@mt@bread;df=nt-1
            else:
                mt,nt=meat(scores,[sub.week]);mi,ni=meat(scores,[sub.grid,sub.week]);V=bread@(mg+mt-mi)@bread;df=min(ng,nt)-1
            V=(V+V.T)/2
            valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
            rec=dict(outcome=outcome,model=label,km=km,covariance=c,valid=valid,events=int(sub["count"].sum()),hours=len(sub),grids=int(sub.grid.nunique()),stations=int(sub.station.nunique()),strata=int(sub.stratum.nunique()),gradient=grad)
            if valid:
                se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df);p=2*student_t.sf(abs(beta/se),df);adj=multipletests(p,method="holm")[1]
                for j,k in enumerate(cols):out.append(dict(rec,term=k,IRR=float(np.exp(beta[j])),lo=float(np.exp(beta[j]-crit*se[j])),hi=float(np.exp(beta[j]+crit*se[j])),p=float(p[j]),holm_p=float(adj[j])))
            else:out.append(rec)
    fit(q,"wet_same","S0_full_ERA5",None)
    for km in [10,20,30]:
        ok=q.distance_km.le(km)&q.station_mm.notna()
        # Preserve whole matched strata: do not drop individual case/control hours.
        keep=ok.groupby(q.stratum).transform("all")
        sub=q[keep].copy()
        assert sub.station_mm.notna().all()
        audit.append(dict(outcome=outcome,km=km,full_events=int(q["count"].sum()),complete_strata_events=int(sub["count"].sum()),complete_strata=int(sub.stratum.nunique()),hours=len(sub),station_wet_hours=int(sub.wet_station.sum())))
        fit(sub,"wet_same","S1_matched_ERA5",km)
        fit(sub,"wet_station","S2_matched_NOAA_exploratory",km)
pd.DataFrame(out).to_csv("revision_station_regression.csv",index=False)
Path("revision_station_regression_audit.json").write_text(json.dumps(audit,indent=2))
print(json.dumps(audit,indent=2))
z=pd.DataFrame(out);print(z[z.term.isin(["wet_same","wet_station"])].to_string(index=False))
