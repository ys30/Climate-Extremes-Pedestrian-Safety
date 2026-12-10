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

from scipy.stats import f as fisher_f
P=Path("r4_gauge_categories");P.mkdir(exist_ok=True)
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
names=["dry","trace","light","moderate","strong","heavy"]
def category(x):
    return pd.cut(x,bins,labels=names,right=False)
paired=q[q.gauge_shift_0.notna()].copy()
assert len(paired)==27914
mat=[];support=[];terms=[];contrasts=[];joint=[];audit=[];sim=[]
for mode in ["end","start"]:
    z=paired.dropna(subset=[mode+"_same"]).copy()
    for scope,v in [("paired",z),("common_A3",q[q.a3_complete])]:
        tab=pd.crosstab(category(v.rain_same),category(v[mode+"_same"]),dropna=False).reindex(index=names,columns=names,fill_value=0)
        for e in names:
            for g in names:
                mat.append(dict(mode=mode,scope=scope,era=e,gauge=g,hours=int(tab.loc[e,g]),fraction=tab.loc[e,g]/tab.loc[e].sum() if tab.loc[e].sum() else np.nan))
z=q[q.a3_complete].copy().reset_index(drop=True)
assert len(z)==26282 and z["count"].sum()==6587
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624"]
def design(v,mode,merged=False):
    v=v.copy()
    same="rain_same" if mode=="era" else mode+"_same"
    future="rain_future" if mode=="era" else mode+"_future"
    # Primary source substitution covers same and future categories and prior indicator.
    if mode!="era":v["wet_prior"]=v[mode+"_prior"].ge(.1-1e-9).astype(int)
    labels=names[1:] if not merged else names[1:-1]
    for prefix,raw in [("rain",same),("future",future)]:
        c=category(v[raw]);assert c.notna().all()
        for n in labels:
            v[prefix+"_"+n]=((c==n)|((c=="heavy")&(n=="strong")&merged)).astype(int)
    return v,controls+["rain_"+n for n in labels]+["future_"+n for n in labels]
def run(v,mode,merged,scenario="observed"):
    v,cols=design(v,mode,merged)
    meta=dict(mode=mode,merged=merged,scenario=scenario,events=float(v["count"].sum()),hours=len(v),strata=v.stratum.nunique())
    for c in cols[9:]:
        support.append(dict(meta,term=c,hours=int(v[c].sum()),events=float(v.loc[v[c].eq(1),"count"].sum())))
    try:
        assert v[cols].nunique().ge(2).all()
        b,B,vg,G,grad,row,score,cond=fit_all(v,cols)
        assert np.isfinite(cond) and cond<=1e12 and np.max(abs(b))<15
        ids=list(v.groupby("stratum",sort=False).indices)
        keys=v.drop_duplicates("stratum").set_index("stratum").loc[ids]
        assert np.max(abs(pd.DataFrame(row).assign(stratum=v.stratum.to_numpy()).groupby("stratum",sort=False).sum().to_numpy()-score))<1e-7
    except (AssertionError,ValueError,np.linalg.LinAlgError) as exc:
        audit.append(dict(meta,status="failed",reason=str(exc)));return
    for cov in ["month","grid"]:
        M,G=meat(score,[keys.month_cluster if cov=="month" else keys.grid]);V=B@M@B;V=(V+V.T)/2
        valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
        audit.append(dict(meta,covariance=cov,status="fitted",valid=valid,clusters=G,condition=cond))
        if not valid:continue
        se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,G-1);p=2*student_t.sf(abs(b/se),G-1);adj=multipletests(p,method="holm")[1]
        for i,n in enumerate(cols):
            terms.append(dict(meta,covariance=cov,term=n,IRR=np.exp(b[i]),lo=np.exp(b[i]-crit*se[i]),hi=np.exp(b[i]+crit*se[i]),p=p[i],holm_p=adj[i]))
        family=[]
        for a,c in [("moderate","trace"),("strong","trace"),("strong","moderate")]:
            l=np.zeros(len(cols));l[cols.index("rain_"+a)]=1;l[cols.index("rain_"+c)]=-1
            delta=l@b;var=l@V@l
            if var<=0:continue
            s=np.sqrt(var);family.append(dict(meta,covariance=cov,contrast=a+"_vs_"+c,ratio=np.exp(delta),lo=np.exp(delta-crit*s),hi=np.exp(delta+crit*s),p=2*student_t.sf(abs(delta/s),G-1)))
        if family:
            for rec,padj in zip(family,multipletests([x["p"] for x in family],method="holm")[1]):contrasts.append(dict(rec,holm_p=padj))
        L=[]
        for n in (names[2:-1] if merged else names[2:]):
            l=np.zeros(len(cols));l[cols.index("rain_"+n)]=1;l[cols.index("rain_trace")]=-1;L.append(l)
        L=np.array(L);W=L@V@L.T;D=L@b;k=len(L)
        ok=bool(np.linalg.matrix_rank(W)==k and np.linalg.eigvalsh(W).min()>0)
        F=float(D@np.linalg.solve(W,D)/k) if ok else None
        joint.append(dict(meta,covariance=cov,valid=ok,F=F,df_num=k,df_den=G-1,p=float(fisher_f.sf(F,k,G-1)) if ok else None))
# Same sample, six categories first; pre-specified >=2 merge is sensitivity, not silent fallback.
for mode in ["era","end","start"]:
    for merged in [False,True]:run(z,mode,merged)
# Expected conditional counts use actual paired gauge assignments, preserve stratum totals.
# No claim that gauge is truth. Constant wet RR and gradient scenarios; no fitting to observed gradient.
for mode in ["end","start"]:
    c=category(z[mode+"_same"])
    for label,rr in [("null",[1]*6),("flat115",[1]+[1.15]*5),("flat130",[1]+[1.3]*5),("flat145",[1]+[1.45]*5),("gradient",[1,1,1.1,1.3,1.4,1.4]),("mixed",[1,1.15,1.2,1.3,1.4,1.4])]:
        v=z.copy()
        weight=c.map(dict(zip(names,rr))).astype(float)
        total=v.groupby("stratum")["count"].transform("sum")
        v["count"]=total*weight/weight.groupby(v.stratum).transform("sum")
        assert np.allclose(v.groupby("stratum")["count"].sum(),z.groupby("stratum")["count"].sum(),atol=1e-9)
        for e in names:
            mask=category(v.rain_same)==e
            sim.append(dict(mode=mode,scenario=label,era=e,hours=int(mask.sum()),expected_events=float(v.loc[mask,"count"].sum()),mean_assigned_rr=float(weight[mask].mean())))
        run(v,"era",True,mode+"_"+label)
for name,rows in [("classification",mat),("support",support),("terms",terms),("contrasts",contrasts),("joint",joint),("audit",audit),("expected_counts",sim)]:
    pd.DataFrame(rows).to_csv(P/(name+".csv"),index=False)
print("AUDIT");print(pd.DataFrame(audit).to_string(index=False))
print("OBSERVED");print(pd.DataFrame(terms).query("scenario=='observed' and covariance=='month' and term.str.startswith('rain_')",engine="python").to_string(index=False))
print("CALIBRATION");print(pd.DataFrame(terms).query("scenario!='observed' and covariance=='month' and term.str.startswith('rain_')",engine="python")[["scenario","term","IRR"]].to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(source_matched_sha256=am["matched_sha256"],notes=["Exploratory gauge proxy, not ground truth. Empirical paired classification includes dry reference. Six-category models and prespecified >=2 merge; report failures. Expected counts preserve matched stratum totals, assign hypothetical RR from actual paired gauge classes, refit ERA5 merged category model; not observed outcomes or a formal measurement-error correction. Simulation intervals not sampling uncertainty for real collisions. Historical covariates held as ERA5; observed gauge models substitute prior, current and future. No parameter tuning."]),indent=2))
