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




P=Path("r4_onset");P.mkdir(exist_ok=True)
panel=Path("panel/revision_timing_full.csv.gz")
pm=json.loads(Path("panel/revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(panel.read_bytes()).hexdigest()==pm["panel_sha256"]
d=pd.read_csv(panel)
assert d["count"].sum()==82037
d["month_cluster"]=pd.to_datetime(d.utc_hour,utc=True).dt.tz_convert("Europe/London").dt.strftime("%Y-%m")
assert d.groupby("stratum").month_cluster.nunique().eq(1).all()
terms=[];audit=[];support=[];contrasts=[]
# Dry antecedent defined by cumulative total below threshold, not each individual hour.
# Future onset requires current hour also dry; persistent means wet current and wet antecedent.
for period in ["all","exclude2022"]:
    for outcome in ["all","ksi_collision"]:
        for duration in [3,6]:
            for threshold in [.1,.5]:
                z=d.copy() if period=="all" else d[d.year.ne(2022)].copy()
                if outcome=="ksi_collision":z["count"]=z.ksi_count
                z=z[z.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
                raw=[z["rain"+str(duration)],z.rain_same,z.rain_future]
                assert all(x.notna().all() and x.min()>=-1e-8 for x in raw)
                past,same,future=[x.ge(threshold-1e-9) for x in raw]
                # mutually exclusive states, dry antecedent/current/future reference.
                state=np.select([same&~past,same&past,~same&~past&future,~same&past&future,~same&past&~future],["onset_same","wet_antecedent_same","onset_future","future_wet_antecedent","dry_after_wet"],default="dry_all")
                labels=["onset_same","wet_antecedent_same","onset_future","future_wet_antecedent","dry_after_wet"]
                meta=dict(period=period,outcome=outcome,duration=duration,threshold=threshold,events=int(z["count"].sum()),hours=len(z),strata=z.stratum.nunique())
                for n in ["dry_all"]+labels:
                    mask=state==n;support.append(dict(meta,state=n,state_hours=int(mask.sum()),state_events=int(z.loc[mask,"count"].sum())))
                    if n!="dry_all":z[n]=mask.astype(int)
                cols=["temp5","hot","cold","wind5","wind_ext"]+labels
                try:
                    assert z[cols].nunique().ge(2).all()
                    b,B,vg,G,grad,row,score,cond=fit_all(z,cols)
                    assert np.isfinite(cond) and cond<=1e12 and np.max(abs(b))<15
                    ids=list(z.groupby("stratum",sort=False).indices)
                    keys=z.drop_duplicates("stratum").set_index("stratum").loc[ids]
                    assert np.max(abs(pd.DataFrame(row).assign(stratum=z.stratum.to_numpy()).groupby("stratum",sort=False).sum().to_numpy()-score))<1e-7
                except (AssertionError,ValueError,np.linalg.LinAlgError) as exc:
                    audit.append(dict(meta,status="failed",reason=str(exc)));continue
                for cov in ["month","grid"]:
                    M,G=meat(score,[keys.month_cluster if cov=="month" else keys.grid]);V=B@M@B;V=(V+V.T)/2
                    valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
                    audit.append(dict(meta,covariance=cov,status="fitted",valid=valid,clusters=G,condition=cond))
                    if not valid:continue
                    se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,G-1);p=2*student_t.sf(abs(b/se),G-1);adj=multipletests(p,method="holm")[1]
                    for i,n in enumerate(cols):terms.append(dict(meta,covariance=cov,term=n,IRR=np.exp(b[i]),lo=np.exp(b[i]-crit*se[i]),hi=np.exp(b[i]+crit*se[i]),p=p[i],holm_p=adj[i]))
                    family=[]
                    for a,c in [("onset_same","wet_antecedent_same"),("onset_future","onset_same")]:
                        l=np.zeros(len(cols));l[cols.index(a)]=1;l[cols.index(c)]=-1
                        delta=l@b;var=l@V@l
                        if var>0:
                            s=np.sqrt(var);family.append(dict(meta,covariance=cov,contrast=a+"_vs_"+c,ratio=np.exp(delta),lo=np.exp(delta-crit*s),hi=np.exp(delta+crit*s),p=2*student_t.sf(abs(delta/s),G-1)))
                    if family:
                        for rec,padj in zip(family,multipletests([x["p"] for x in family],method="holm")[1]):contrasts.append(dict(rec,holm_p=padj))
for name,rows in [("terms",terms),("audit",audit),("support",support),("contrasts",contrasts)]:pd.DataFrame(rows).to_csv(P/(name+".csv"),index=False)
print("AUDIT");print(pd.DataFrame(audit).to_string(index=False))
print("PRIMARY");print(pd.DataFrame(terms).query("outcome=='all' and covariance=='month' and term in @labels").to_string(index=False))
print("CONTRASTS");print(pd.DataFrame(contrasts).query("outcome=='all' and covariance=='month'").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=pm["panel_sha256"],planned_fits=16,notes=["Retrospective onset proxy, not observed onset or continuous rainfall. Antecedent cumulative total < threshold defines dry. Future onset requires current dry; same-hour onset ignores subsequent state. Wet antecedent does not prove uninterrupted rain. Mutually exclusive states, reference all dry. Future exposure is diagnostic, not causal. Temperature and wind controls retained; historical rainfall defines states rather than additional independent predictors. Month covariance primary, grid sensitivity. Holm within each coefficient or two-contrast family, no global correction."]),indent=2))
