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

from scipy.stats import f as fisher_f
P=Path("r3_intensity");P.mkdir(exist_ok=True)
# Frozen V17.1B reference; no new model or exposure definition.
old=pd.read_csv("prior/terms.csv")
cols=specs["category_future"]
assert len(cols)==19
pairs=[("moderate_vs_trace","moderate","trace_light"),("strong_vs_trace","strong","trace_light"),("strong_vs_moderate","strong","moderate")]
def vector(a,b):
    v=np.zeros(len(cols));v[cols.index("rain_"+a)]=1;v[cols.index("rain_"+b)]=-1
    return v
L=np.array([vector(n,"trace_light") for n in ["light","moderate","strong","heavy"]])
L3=np.array([vector(n,"trace_light") for n in ["light","moderate","strong"]])
terms=[];direct=[];joint=[];audit=[]
for period,q0 in [("all",d),("exclude2022",d[d.year.ne(2022)])]:
    for outcome in ["all","ksi_collision"]:
        q=q0.copy()
        if outcome=="ksi_collision":q["count"]=q.ksi_count
        q=q[q.groupby("stratum")["count"].transform("sum").gt(0)].reset_index(drop=True)
        meta=dict(period=period,outcome=outcome,events=int(q["count"].sum()),hours=len(q),strata=int(q.stratum.nunique()))
        assert q[cols].nunique().ge(2).all()
        beta,bread,cov,G,grad,row,score,condition=fit_all(q,cols)
        assert np.isfinite(condition) and condition<=1e12
        order=list(q.groupby("stratum",sort=False).indices)
        keys=q.drop_duplicates("stratum").set_index("stratum").loc[order]
        ss=pd.DataFrame(row,columns=cols).assign(stratum=q.stratum.to_numpy()).groupby("stratum",sort=False).sum()
        assert list(ss.index)==order and np.max(np.abs(ss.to_numpy()-score))<1e-7
        mg,ng=meat(score,[keys.grid])
        assert np.linalg.norm(cov-bread@mg@bread)/max(np.linalg.norm(cov),1e-30)<1e-7
        for method in ["month","grid"]:
            M,G=meat(score,[keys.month_cluster if method=="month" else keys.grid])
            V=bread@M@bread;V=(V+V.T)/2
            assert np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all()
            df=G-1;crit=student_t.ppf(.975,df)
            se=np.sqrt(np.diag(V));p=2*student_t.sf(abs(beta/se),df);holm=multipletests(p,method="holm")[1]
            ref=old[(old.period==period)&(old.subset=="all")&(old.outcome==outcome)&(old.spec=="category_future")&(old.covariance==method)].set_index("term").loc[cols]
            assert len(ref)==19
            err=max(np.max(abs(np.exp(beta)-ref.IRR)),np.max(abs(np.exp(beta-crit*se)-ref.lo)),np.max(abs(np.exp(beta+crit*se)-ref.hi)))
            assert err<1e-6,err
            m=dict(meta,covariance=method,clusters=G,df=df)
            audit.append(dict(m,condition=condition,gradient=grad,prior_parity_max_abs_error=float(err)))
            for i,n in enumerate(cols):terms.append(dict(m,term=n,IRR=np.exp(beta[i]),lo=np.exp(beta[i]-crit*se[i]),hi=np.exp(beta[i]+crit*se[i]),p=p[i],holm_p=holm[i]))
            family=[]
            for name,a,b in pairs:
                v=vector(a,b);delta=v@beta;var=v@V@v
                assert var>0
                s=np.sqrt(var)
                family.append(dict(m,contrast=name,ratio=np.exp(delta),lo=np.exp(delta-crit*s),hi=np.exp(delta+crit*s),p=2*student_t.sf(abs(delta/s),df)))
            for rec,adj in zip(family,multipletests([x["p"] for x in family],method="holm")[1]):direct.append(dict(rec,holm_p=adj))
            for label,C in [("five_wet_categories_equal",L),("four_wet_categories_below_5mm_equal",L3)]:
                delta=C@beta;W=C@V@C.T;k=len(C)
                # No generalized inverse or covariance repair: rank failure is reported.
                valid=bool(np.linalg.matrix_rank(W)==k and np.linalg.eigvalsh(W).min()>0)
                statistic=float(delta@np.linalg.solve(W,delta)/k) if valid else None
                joint.append(dict(m,test=label,valid=valid,df_num=k,df_den=df,F=statistic,p=float(fisher_f.sf(statistic,k,df)) if valid else None))
for name,rows in [("terms",terms),("direct_contrasts",direct),("joint_tests",joint),("audit",audit)]:
    pd.DataFrame(rows).to_csv(P/(name+".csv"),index=False)
assert len(audit)==8 and len(direct)==24 and len(joint)==16 and len(terms)==152
print("DIRECT");print(pd.DataFrame(direct).to_string(index=False))
print("JOINT");print(pd.DataFrame(joint).to_string(index=False))
print("AUDIT");print(pd.DataFrame(audit).to_string(index=False))
(P/"manifest.json").write_text(json.dumps({"panel_sha256":json.loads(Path("revision_timing_full_manifest.json").read_text())["panel_sha256"],"reference_run":48353419965,"notes":["Primary all-collision whole-stratum month covariance, full and exclusion-2022; KSI and grid covariance sensitivity.","Three prespecified contrasts per period/outcome/covariance, Holm within each three-test family.","Five wet-category equality omnibus excludes dry reference; four below-5mm wet-category equality is a sensitivity test due to sparse heavy observations. Omnibus F reference approximate, not an ordered trend test.","No new threshold selection, no model search; parity with all 19 original IRRs and intervals required. No claim of monotonicity from rejecting equality."]},indent=2))
