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

P=Path("v177_severity");P.mkdir(exist_ok=True)
terms=[];joint=[];audit=[]
for period in ["all","exclude2022","exclude2023"]:
    b=d.copy() if period=="all" else d[d.year.ne(int(period[-4:]))].copy()
    for spec in ["M3_future","category_future"]:
        cols=specs[spec];k=len(cols);fits=[];failed=False
        for outcome in ["ksi","nonksi"]:
            q=b.copy()
            q["count"]=q.ksi_count if outcome=="ksi" else q["count"]-q.ksi_count
            assert q["count"].ge(0).all()
            q=q[q.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
            try:beta,bread,cov,G,grad,row,score,condition=fit_all(q,cols)
            except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
                audit.append(dict(period=period,spec=spec,outcome=outcome,status="failed",reason=str(exc)));failed=True;break
            if not np.isfinite(condition) or condition>1e12:
                audit.append(dict(period=period,spec=spec,outcome=outcome,status="unstable",condition=float(condition)));failed=True;break
            order=list(q.groupby("stratum",sort=False).indices)
            keys=q.drop_duplicates("stratum").set_index("stratum").loc[order]
            assert q.groupby("stratum").month_cluster.nunique().eq(1).all()
            sc=pd.DataFrame(score,index=order)
            fits.append((beta,bread,sc,keys,int(q["count"].sum())))
        if failed:continue
        a,c=fits
        # Each outcome has its own conditional stratum total; strata absent for one outcome
        # contribute zero score for that outcome. Preserve cross-outcome covariance.
        ix=a[2].index.union(c[2].index,sort=False)
        S=np.column_stack([a[2].reindex(ix,fill_value=0).to_numpy(),c[2].reindex(ix,fill_value=0).to_numpy()])
        keys=b.drop_duplicates("stratum").set_index("stratum").loc[ix]
        B=np.zeros((2*k,2*k));B[:k,:k]=a[1];B[k:,k:]=c[1]
        beta=np.r_[a[0],c[0]]
        focus=["wet_same"] if spec=="M3_future" else ["rain_"+n for n in names[1:]]
        L=np.zeros((len(focus),2*k))
        for j,n in enumerate(focus):
            i=cols.index(n);L[j,i]=1;L[j,k+i]=-1
        for label,key in [("month","month_cluster"),("grid","grid")]:
            M,G=meat(S,[keys[key]])
            V=B@M@B;V=(V+V.T)/2
            C=L@V@L.T;C=(C+C.T)/2
            valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(C)>0).all())
            rank=int(np.linalg.matrix_rank(C));df=G-1
            meta=dict(period=period,spec=spec,covariance=label,clusters=G,ksi_events=a[4],nonksi_events=c[4],valid=valid,contrast_rank=rank)
            audit.append(dict(meta,status="fitted"))
            if not valid:continue
            est=L@beta;se=np.sqrt(np.diag(C));crit=student_t.ppf(.975,df)
            p=2*student_t.sf(abs(est/se),df);adj=multipletests(p,method="holm")[1]
            for j,n in enumerate(focus):
                # Exploratory equivalence margin, not a clinically established threshold.
                qcrit=student_t.ppf(.95,df)
                lo90=float(np.exp(est[j]-qcrit*se[j]));hi90=float(np.exp(est[j]+qcrit*se[j]))
                terms.append(dict(meta,term=n,ratio=float(np.exp(est[j])),lo=float(np.exp(est[j]-crit*se[j])),hi=float(np.exp(est[j]+crit*se[j])),p=float(p[j]),holm_p=float(adj[j]),lo90=lo90,hi90=hi90,within_exploratory_margin=bool(lo90>1/1.1 and hi90<1.1)))
            if rank==len(focus) and np.linalg.eigvalsh(C).min()>0:
                from scipy.stats import f
                W=float(est@np.linalg.solve(C,est));joint.append(dict(meta,statistic=W/len(focus),df1=len(focus),df2=df,p=float(f.sf(W/len(focus),len(focus),df))))
for name,z in [("contrasts",terms),("joint",joint),("audit",audit)]:pd.DataFrame(z).to_csv(P/(name+".csv"),index=False)
assert len([x for x in terms if x["period"]=="all" and x["covariance"]=="month" and x["spec"]=="M3_future"])==1
print(pd.DataFrame(terms).to_string(index=False))
print(pd.DataFrame(joint).to_string(index=False))
(P/"manifest.json").write_text(json.dumps(dict(panel_sha256=m["panel_sha256"],notes=["KSI/non-KSI collision occurrence coefficient differences, not conditional severity probabilities.","Exact whole-stratum stacked scores retain cross-outcome dependence.","Joint Wald F reference is approximate; Holm within intensity contrast family.","Exploratory symmetric ratio margin 1/1.1 to 1.1 is not clinically justified or preregistered; marginal 90% intervals only, no global equivalence claim."]),indent=2))
