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

P=Path("v155fg");P.mkdir(exist_ok=True)
# Prespecified exploratory interaction: continuous wind per 5 m/s centered at 5 m/s,
# with current-hour wet indicator; historical and subsequent precipitation retained.
d["wind_centered"]=d.wind5-1
d["wind_x_wet"]=d.wind_centered*d.wet_same
base=specs["M3_future"]
interaction=base+["wind_x_wet"]
rows=[];effects=[];audit=[];influence=[];deletions=[]
def prepare(q0,outcome):
    q=q0.copy()
    if outcome=="ksi_collision":q["count"]=q.ksi_count
    return q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
def evaluate(q,cols,meta,store,contrasts=False):
    beta,bread,cov,G,grad,scores=fit_all(q,cols)
    mg,ng=meat(scores,[q.grid]);mt,nt=meat(scores,[q.week]);mi,ni=meat(scores,[q.grid,q.week])
    for label,V,df in [("grid",cov,G-1),("week",bread@(mg+mt-mi)@bread,min(ng,nt)-1)]:
        V=(V+V.T)/2
        eig=float(np.linalg.eigvalsh(V).min());valid=bool(eig>=-1e-10 and (np.diag(V)>0).all())
        rec=dict(meta,covariance=label,valid=valid,gradient=grad,min_eigenvalue=eig,events=int(q["count"].sum()),hours=len(q),grids=G)
        if not valid:store.append(rec);continue
        se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df);p=2*student_t.sf(abs(beta/se),df);adj=multipletests(p,method="holm")[1]
        for i,n in enumerate(cols):
            store.append(dict(rec,term=n,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(p[i]),holm_p=float(adj[i])))
        if contrasts:
            for w in [2.5,5.,7.5,10.]:
                c=np.zeros(len(cols));c[cols.index("wet_same")]=1;c[cols.index("wind_x_wet")]=w/5-1
                v=float(c@beta);se0=float(np.sqrt(c@V@c))
                effects.append(dict(rec,wind_m_s=w,IRR=float(np.exp(v)),lo=float(np.exp(v-crit*se0)),hi=float(np.exp(v+crit*se0)),dry_hours_near=int(((abs(q.wind5*5-w)<=1)&q.wet_same.eq(0)).sum()),wet_hours_near=int(((abs(q.wind5*5-w)<=1)&q.wet_same.eq(1)).sum())))
    return beta,bread,scores,grad
for period in ["all","exclude2022","2021","2022","2023","2024","2025"]:
    q0=d if period=="all" else d[d.year.ne(2022)] if period=="exclude2022" else d[d.year.eq(int(period))]
    for outcome in ["all","ksi_collision"]:
        q=prepare(q0,outcome)
        for label,cols in [("base",base),("interaction",interaction)]:
            evaluate(q,cols,dict(period=period,outcome=outcome,spec=label),rows,label=="interaction")
# Influence diagnostic uses exact deletion refits following first-order score ranking.
# Deleting grids removes whole matched strata. Rank by absolute approximate shift of
# containing-hour coefficient in the corrected binary model, not by outcome direction.
for outcome in ["all","ksi_collision"]:
    q=prepare(d[d.year.eq(2023)],outcome)
    beta,bread,scores,grad=evaluate(q,base,dict(period="2023",outcome=outcome,deleted=0),deletions)
    sg=pd.DataFrame(scores,columns=base).assign(grid=q.grid.to_numpy()).groupby("grid").sum()
    i=base.index("wet_same");delta=-(sg.to_numpy()@bread.T)[:,i]
    ranked=pd.DataFrame({"grid":sg.index,"approx_beta_shift":delta})
    ranked["abs_shift"]=abs(ranked.approx_beta_shift)
    ranked=ranked.sort_values(["abs_shift","grid"],ascending=[False,True]).reset_index(drop=True)
    ranked["rank"]=np.arange(1,len(ranked)+1);ranked["outcome"]=outcome
    ranked["events"]=ranked.grid.map(q.groupby("grid")["count"].sum())
    influence.extend(ranked.to_dict("records"))
    for n in [1,5,10]:
        drop=ranked.grid.iloc[:n];z=q[~q.grid.isin(drop)].reset_index(drop=True)
        evaluate(z,base,dict(period="2023",outcome=outcome,deleted=n),deletions)
        audit.append(dict(outcome=outcome,deleted=n,removed_grids=drop.tolist(),removed_events=int(q["count"].sum()-z["count"].sum())))
for name,records in [("interaction_terms",rows),("interaction_conditional_effects",effects),("influence_grid_ranking",influence),("influence_refits",deletions)]:
    pd.DataFrame(records).to_csv(P/(name+".csv"),index=False)
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],notes=["Exploratory wind by current-hour wet interaction, not causal effect modification.","Holm across coefficients within each fit; annual fits not independent and no global annual interaction test.","Conditional wet IRRs at fixed wind have pointwise intervals; near-wind support counts are descriptive.","Influence ranking is a first-order approximation; reported deletion fits are exact; ranking and deletion are data-adaptive sensitivity, not independent validation."],deletions=audit),indent=2))
print(pd.DataFrame(rows).query("spec=='interaction' and covariance=='week' and term=='wind_x_wet'").to_string(index=False))
print(pd.DataFrame(deletions).query("covariance=='week' and term=='wet_same'").to_string(index=False))
