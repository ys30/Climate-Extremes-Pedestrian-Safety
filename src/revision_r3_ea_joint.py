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
terms=[];audit=[];contrasts=[];support=[];agreement=[]
for w in ["prior","same","future"]:
    v=q.dropna(subset=["end_"+w,"start_"+w])
    for mode in ["end","start"]:
        agreement.append(dict(window=w,mode=mode,hours=len(v),pearson=v[{"prior":"rain1","same":"rain_same","future":"rain_future"}[w]].corr(v[mode+"_"+w]),wet_fraction=v[mode+"_"+w].ge(.1-1e-9).mean()))
def fit(z,model,threshold,meta):
    z=z.copy()
    mode=model.split("_")[0]
    z["wet_same"]=z["rain_same" if model=="era" else mode+"_same"].ge(threshold-1e-9).astype(int)
    if model.endswith("_three"):
        for w in ["prior","future"]:z["wet_"+w]=z[mode+"_"+w].ge(.1-1e-9).astype(int)
    info=dict(meta,model=model,events=int(z["count"].sum()),hours=len(z),strata=z.stratum.nunique(),grids=z.grid.nunique(),stations=z.station.nunique())
    support.append(dict(info,wet_hours=int(z.wet_same.sum()),wet_events=int(z.loc[z.wet_same.eq(1),"count"].sum())))
    try:
        assert z[cols].nunique().ge(2).all()
        beta,B,Vg,G,grad,row,score,condition=fit_all(z,cols)
        assert np.isfinite(condition) and condition<=1e12
        order=list(z.groupby("stratum",sort=False).indices)
        keys=z.drop_duplicates("stratum").set_index("stratum").loc[order]
        ss=pd.DataFrame(row,columns=cols).assign(stratum=z.stratum.to_numpy()).groupby("stratum",sort=False).sum()
        assert list(ss.index)==order and np.max(np.abs(ss.to_numpy()-score))<1e-7
        mg,_=meat(score,[keys.grid])
        assert np.linalg.norm(Vg-B@mg@B)/max(np.linalg.norm(Vg),1e-30)<1e-7
    except (AssertionError,ValueError,np.linalg.LinAlgError) as exc:
        audit.append(dict(info,status="fit_failed",reason=str(exc)));return None
    for method in ["month","grid"]:
        M,G=meat(score,[keys.month_cluster if method=="month" else keys.grid])
        V=B@M@B;V=(V+V.T)/2
        valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
        audit.append(dict(info,status="fitted",covariance=method,valid=valid,clusters=G,rank=int(np.linalg.matrix_rank(V)),condition=float(condition)))
        if not valid:continue
        se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,G-1);p=2*student_t.sf(abs(beta/se),G-1)
        for i,n in enumerate(cols):
            terms.append(dict(info,covariance=method,clusters=G,term=n,IRR=np.exp(beta[i]),lo=np.exp(beta[i]-crit*se[i]),hi=np.exp(beta[i]+crit*se[i]),p=p[i],holm_p=multipletests(p,method="holm")[1][i]))
    return beta,B,score,keys
def compare(x,y,meta,label):
    if x is None or y is None:return
    bx,Bx,sx,kx=x;by,By,sy,ky=y
    assert kx.index.equals(ky.index)
    i=cols.index("wet_same")
    delta=by[i]-bx[i];influence=(sy@By.T)[:,i]-(sx@Bx.T)[:,i]
    for method in ["month","grid"]:
        M,G=meat(influence[:,None],[kx.month_cluster if method=="month" else kx.grid])
        var=float(M[0,0])
        if not np.isfinite(var) or var<=0:continue
        se=np.sqrt(var);crit=student_t.ppf(.975,G-1)
        contrasts.append(dict(meta,contrast=label,covariance=method,clusters=G,ratio=np.exp(delta),lo=np.exp(delta-crit*se),hi=np.exp(delta+crit*se),p=2*student_t.sf(abs(delta/se),G-1)))
for task,models in [("a2",["era","end_one","start_one"]),("a3",["era","end_one","start_one","end_three","start_three"])]:
    for outcome in ["all","ksi_collision"]:
        z=q[q[task+"_complete"]].copy()
        if outcome=="ksi_collision":z["count"]=z.ksi_count
        z=z[z.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
        assert len(z)>0
        for threshold in [.1,.2,.5,1.]:
            meta=dict(task=task,outcome=outcome,threshold=threshold)
            fits={m:fit(z,m,threshold,meta) for m in models}
            pairs=[("end_one","start_one"),("era","end_one"),("era","start_one")]
            if task=="a3":pairs += [("end_one","end_three"),("start_one","start_three"),("end_three","start_three"),("era","end_three"),("era","start_three")]
            for x,y in pairs:compare(fits[x],fits[y],meta,y+"_vs_"+x)
c=pd.DataFrame(contrasts)
if len(c):c["holm_thresholds"]=c.groupby(["task","outcome","contrast","covariance"]).p.transform(lambda x:multipletests(x,method="holm")[1])
for name,df in [("terms",pd.DataFrame(terms)),("audit",pd.DataFrame(audit)),("support",pd.DataFrame(support)),("paired_contrasts",c),("timestamp_agreement",pd.DataFrame(agreement)),("station_audit",audit0)]:
    df.to_csv(P/(name+".csv"),index=False)
print("FIT AUDIT");print(pd.DataFrame(audit).groupby(["task","status","covariance","valid"],dropna=False).size().to_string())
print("PRIMARY RESULTS");print(pd.DataFrame(terms).query("outcome=='all' and covariance=='month' and term=='wet_same'").to_string(index=False))
print("PRIMARY CONTRASTS");print(c.query("outcome=='all' and covariance=='month'").to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(source_matched_sha256=am["matched_sha256"],planned_fits=64,notes=["Fixed 88 stations, 94 original grids, 2024 only. A2 common complete strata across start/end containing hour, A3 stricter common strata across all three windows under both assumptions. No comparison of coefficients across different samples as a paired effect.","A3 replaces adjacent three hours only; older precipitation and temperature/wind remain ERA5. Prior/future threshold fixed at .1 mm, current varies.","Within-fit Holm across 11 terms; source comparisons exploratory Holm across four thresholds per contrast/outcome/task/covariance. No global multiplicity control.","Month covariance primary (12 clusters), grid sensitivity. Numerical validity checks are not guarantees of asymptotic calibration.","Start/end sensitivity does not establish official timestamp semantics. No causal effect or gold-standard validation claim."]),indent=2))
