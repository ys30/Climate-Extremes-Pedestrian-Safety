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


import ast
from scipy.stats import norm
d=pd.read_csv("revision_timing_full.csv.gz")
m=json.loads(Path("revision_timing_full_manifest.json").read_text())
assert hashlib.sha256(Path("revision_timing_full.csv.gz").read_bytes()).hexdigest()==m["panel_sha256"]
assert d["count"].sum()==82037 and not d.duplicated(["grid","utc_hour"]).any()
for n,a in {"same":d.rain_same,"prior":d.rain1,"r13":d.rain3-d.rain1,"r36":d.rain6-d.rain3,"r624":d.rain24-d.rain6,"future":d.rain_future}.items():
    assert a.notna().all() and a.min()>=-1e-8
    d["wet_"+n]=(a>=.1-1e-9).astype(int)
bins=[-1e-8,.1-1e-9,.5,1.,2.,5.,np.inf]
names=["dry","trace_light","light","moderate","strong","heavy"]
for prefix,raw in [("rain",d.rain_same),("future",d.rain_future)]:
    z=pd.cut(raw,bins=bins,labels=names,right=False);assert z.notna().all()
    for n in names[1:]:d[prefix+"_"+n]=(z==n).astype(int)
controls=["temp5","hot","cold","wind5","wind_ext","wet_prior","wet_r13","wet_r36","wet_r624"]
specs={"binary":controls+["wet_same"],"binary_future":controls+["wet_same","wet_future"],"category_future":controls+["rain_"+n for n in names[1:]]+["future_"+n for n in names[1:]]}


import urllib.request
import geopandas as gpd
from shapely.geometry import Point,box
from shapely.ops import unary_union
# Natural Earth 1:10m land polygons, pinned release; use global land, not political boundaries.
url="https://raw.githubusercontent.com/nvkelso/natural-earth-vector/v5.1.2/geojson/ne_10m_land.geojson"
p=Path("ne_10m_land.geojson")
urllib.request.urlretrieve(url,p)
land=gpd.read_file(p).to_crs(4326)
# Clip in geographic coordinates BEFORE projecting: intersecting a bounding
# box alone retains huge Eurasian polygons extending beyond the CRS area.
from shapely import make_valid
bounds=box(-12,48,5,62)
land=land[land.intersects(bounds)].copy()
invalid_source=int((~land.is_valid).sum())
land.geometry=land.geometry.map(make_valid).intersection(bounds)
land=land[~land.is_empty].copy().explode(index_parts=False)
land=land[land.geom_type.isin(["Polygon","MultiPolygon"])].to_crs(27700)
invalid_projected=int((~land.is_valid).sum())
land.geometry=land.geometry.map(make_valid)
land=land.explode(index_parts=False)
land=land[land.geom_type.isin(["Polygon","MultiPolygon"])]
geom=unary_union(land.geometry)
assert geom.is_valid and not geom.is_empty
print("geometry audit",invalid_source,invalid_projected,geom.bounds)
assert all(np.isfinite(geom.bounds))
# Artificial clipping edges must lie well outside the study region.
clip_boundary=gpd.GeoSeries([bounds.boundary],crs=4326).to_crs(27700).iloc[0]
grids=sorted(d.grid.unique())
records=[]
for g in grids:
    lat,lon=ast.literal_eval(g)
    pt=gpd.GeoSeries([Point(lon,lat)],crs=4326).to_crs(27700).iloc[0]
    # Local projected 25-km square is a support proxy, not the exact ERA5 native cell.
    assert bounds.contains(Point(lon,lat)) and pt.distance(clip_boundary)>100000
    patch=box(pt.x-12500,pt.y-12500,pt.x+12500,pt.y+12500)
    inside=bool(geom.covers(pt))
    signed=(1 if inside else -1)*pt.distance(geom.boundary)/1000
    fraction=geom.intersection(patch).area/patch.area
    assert 0<=fraction<=1+1e-8
    records.append(dict(grid=g,latitude=lat,longitude=lon,center_on_land=inside,signed_coast_distance_km=signed,land_fraction_25km=float(min(1,fraction))))
geo=pd.DataFrame(records)
assert len(geo)==200 and geo.center_on_land.any()
geo.to_csv("revision_coastal_grid_audit.csv",index=False)
d=d.merge(geo,on="grid",validate="many_to_one")
d["week"]=pd.to_datetime(d.utc_hour,utc=True).dt.strftime("%G-%V")
masks={"all":np.ones(len(d),bool),"center_land":d.center_on_land,"inland_10km":d.signed_coast_distance_km.ge(10),"inland_25km":d.signed_coast_distance_km.ge(25),"land_fraction_90":d.land_fraction_25km.ge(.9)}
out=[];audit=[]
for period,base in [("all",np.ones(len(d),bool)),("exclude2022",d.year.ne(2022))]:
    for subset,mask in masks.items():
        for outcome in ["all","ksi_collision"]:
            q=d[base&mask].copy()
            if outcome=="ksi_collision":q["count"]=q.ksi_count
            q=q[q.groupby("stratum")["count"].transform("sum")>0].reset_index(drop=True)
            for spec in ["binary_future","category_future"]:
                cols=specs[spec]
                meta=dict(period=period,subset=subset,outcome=outcome,spec=spec,events=int(q["count"].sum()),hours=len(q),grids=int(q.grid.nunique()),strata=int(q.stratum.nunique()))
                if q.grid.nunique()<10 or (q[cols].nunique()<2).any():
                    audit.append(dict(meta,status="insufficient_support"));continue
                try:beta,bread,cov,G,grad,row=fit_all(q,cols)
                except (AssertionError,np.linalg.LinAlgError,ValueError) as exc:
                    audit.append(dict(meta,status="fit_failed",reason=str(exc)));continue
                mg,ng=meat(row,[q.grid]);mt,nt=meat(row,[q.week]);mi,ni=meat(row,[q.grid,q.week])
                audit.append(dict(meta,status="fitted",gradient=grad))
                for label,V,df in [("grid",cov,G-1),("week",bread@(mg+mt-mi)@bread,min(ng,nt)-1)]:
                    V=(V+V.T)/2;valid=bool(np.linalg.eigvalsh(V).min()>=-1e-10 and (np.diag(V)>0).all())
                    rec=dict(meta,covariance=label,valid=valid)
                    if not valid:out.append(rec);continue
                    se=np.sqrt(np.diag(V));crit=student_t.ppf(.975,df);pval=2*student_t.sf(abs(beta/se),df);adj=multipletests(pval,method="holm")[1]
                    for i,k in enumerate(cols):
                        out.append(dict(rec,term=k,IRR=float(np.exp(beta[i])),lo=float(np.exp(beta[i]-crit*se[i])),hi=float(np.exp(beta[i]+crit*se[i])),p=float(pval[i]),holm_p=float(adj[i])))
z=pd.DataFrame(out);assert not z.empty
z.to_csv("revision_coastal_terms.csv",index=False)
Path("revision_coastal_manifest.json").write_text(json.dumps(dict(source=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),invalid_source=invalid_source,invalid_projected=invalid_projected,note="Natural Earth coastline and projected square support proxy, not native ERA5 land-sea mask",audit=audit),indent=2,allow_nan=False))
print(geo.describe(include="all").to_string())
print(z[z.outcome.eq("all")&z.covariance.eq("week")&z.term.isin(["wet_same","rain_light","rain_moderate","rain_strong"])].to_string(index=False))
