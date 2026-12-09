from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,ScalarFormatter
from matplotlib.patches import Rectangle
P=Path("v179_figures");P.mkdir(exist_ok=True)
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"figure.dpi":150})
m=pd.read_csv("month/terms.csv");s=pd.read_csv("month/support.csv");c=pd.read_csv("severity/contrasts.csv")
p=pd.read_csv("proxy/intensity_proxy.csv");sim=pd.read_csv("simulation/summary.csv")
g=pd.read_csv("coast/revision_coastal_grid_audit.csv")
names=["trace_light","light","moderate","strong","heavy"]
labels=["0.1–<0.5","0.5–<1","1–<2","2–<5","≥5"]
def save(fig,n):
    fig.tight_layout()
    for ext in ["pdf","png"]:fig.savefig(P/(n+"."+ext),dpi=300,bbox_inches="tight")
    plt.close(fig)
def forest(ax,q,labels,estimate="IRR"):
    assert len(q)==len(labels) and len(q)>0
    assert np.isfinite(q[[estimate,"lo","hi","holm_p"]]).all().all()
    assert (q.lo<=q[estimate]).all() and (q.hi>=q[estimate]).all()
    y=np.arange(len(q))[::-1]
    ax.axvline(1,color="0.5",linestyle="--",linewidth=1)
    for i,(_,v) in enumerate(q.iterrows()):
        ax.errorbar(v[estimate],y[i],xerr=[[v[estimate]-v.lo],[v.hi-v[estimate]]],fmt="o",color="#285b79",mfc="#285b79" if v.holm_p<.05 else "white",capsize=3)
    ax.set_yticks(y,labels)
    ax.xaxis.set_major_locator(MaxNLocator(5));ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
    ax.set_xlabel(("IRR" if estimate=="IRR" else "KSI/non-KSI IRR ratio")+" (95% CI)")
    ax.set_ylim(-.6,len(q)-.4)
def select(period,subset="all",outcome="all"):
    a=m[(m.period==period)&(m.subset==subset)&(m.outcome==outcome)&(m.covariance=="month")&(m.spec=="category_future")]
    return a.set_index("term").loc[["rain_"+n for n in names]].reset_index()
# Window geometry: h is the containing-hour start, not the collision time.
fig,ax=plt.subplots(figsize=(10,3))
for l,r,label in [(-24,-6,"6–24 h"),(-6,-3,"3–6 h"),(-3,-1,"1–3 h"),(-1,0,"Preceding"),(0,1,"Containing"),(1,2,"Subsequent")]:
    ax.add_patch(Rectangle((l,.2),r-l,.45,facecolor="#b8d2df" if l<0 else "#e4c8a1",edgecolor="white"))
    ax.text((l+r)/2,.43,label,ha="center",va="center",fontsize=8,rotation=90 if r-l<=1 else 0)
ax.axvline(.65,color="#9f4d39",linewidth=2)
ax.annotate("Collision (illustrative minute)",(.65,.7),xytext=(-8,1.12),arrowprops={"arrowstyle":"->"})
ax.set_xticks([-24,-6,-3,-1,0,1,2],["h−24","h−6","h−3","h−1","h","h+1","h+2"],rotation=45)
ax.set_xlim(-24.5,2.5);ax.set_ylim(0,1.4);ax.set_yticks([]);ax.set_xlabel("UTC hour boundaries")
save(fig,"Figure_1_windows")
fig,axs=plt.subplots(1,2,figsize=(9,4),sharey=False)
for ax,period,title in zip(axs,["all","exclude2022"],["All years","Excluding 2022"]):
    q=select(period);forest(ax,q,labels);ax.set_title(title)
fig.suptitle("Containing-hour precipitation; dry/trace below 0.1 mm/h is reference")
save(fig,"Figure_2_intensity")
# Geography sensitivity from completed initial month audit, not pending expanded grid.
fig,axs=plt.subplots(1,2,figsize=(10,4))
subsets=["all","center_land","inland_10km","inland_25km","land_fraction_90"]
sl=["All grids","Land-centred","Inland ≥10 km","Inland ≥25 km","Land fraction ≥90%"]
for ax,term,title in zip(axs,["rain_moderate","rain_strong"],["1–<2 mm/h","2–<5 mm/h"]):
    q=pd.concat([select("exclude2022",sub).query("term==@term") for sub in subsets],ignore_index=True)
    forest(ax,q,sl);ax.set_title(title)
fig.suptitle("Geographic sensitivity, excluding 2022; month covariance")
save(fig,"Figure_3_robustness")
fig,ax=plt.subplots(figsize=(7,4))
q=c.query("period=='all' and covariance=='month' and spec=='category_future'").set_index("term").loc[["rain_"+n for n in names]].reset_index()
forest(ax,q,labels,"ratio");ax.set_title("Severity-group association contrasts")
save(fig,"Figure_4_severity")
fig,ax=plt.subplots(figsize=(8,4))
x=np.arange(6);order=["<0.1","0.1-<0.5","0.5-<1","1-<2","2-<5",">=5"]
for j,(proxy,label) in enumerate([("police_rain","Police-recorded rain"),("police_wet_surface","Wet/damp surface")]):
    q=p.query("period=='all' and half=='all' and proxy==@proxy").set_index("intensity").loc[order]
    ax.bar(x+(j-.5)*.36,100*q.positive_fraction,width=.36,label=label)
ax.set_xticks(x,["<0.1"]+labels);ax.set_ylim(0,108);ax.set_ylabel("Positive among valid records (%)");ax.set_xlabel("Containing-hour precipitation (mm/h)");ax.legend(frameon=False)
ax.text(5,104,"n=18 / 16",ha="center",fontsize=8)
save(fig,"Figure_5_police_proxy")
fig,axs=plt.subplots(1,2,figsize=(11,4.5))
q=sim.query("period=='all' and true_IRR==1.3 and trace_IRR==1.0").set_index("scenario")
for ax,ids,labs in [(axs[0],["aligned_05","prior_05","future_05","aligned_01","prior_01","future_01"],["Aligned, 0.5","Prior, 0.5","Subsequent, 0.5","Aligned, 0.1","Prior, 0.1","Subsequent, 0.1"]),(axs[1],["misclass_fp0.00_fn0.00","misclass_fp0.05_fn0.05","misclass_fp0.10_fn0.10","misclass_fp0.10_fn0.20","misclass_fp0.20_fn0.10"],["0% / 0%","5% / 5%","10% / 10%","10% / 20%","20% / 10%"])]:
    v=q.loc[ids];y=np.arange(len(v))[::-1]
    ax.barh(y,v.mean_IRR-1,left=1,color="#7099af")
    ax.set_yticks(y,labs);ax.set_xlim(1,1.34);ax.axvline(1.3,linestyle="--",color="0.4");ax.set_xlabel("Synthetic IRR")
axs[0].set_title("Window and threshold (mm)");axs[1].set_title("False-positive / false-negative rates")
save(fig,"Figure_6_simulation")
assert len(g)==200 and g.grid.is_unique
# Pinned public-domain Natural Earth geometry, clipped to the study-region view.
import urllib.request
from shapely.geometry import shape,box
url="https://raw.githubusercontent.com/nvkelso/natural-earth-vector/v5.1.2/geojson/ne_10m_land.geojson"
raw=urllib.request.urlopen(url,timeout=120).read()
region=box(-9,49,3,61)
fig,ax=plt.subplots(figsize=(6,7))
def draw(poly):
    if poly.geom_type=="Polygon":
        x,y=poly.exterior.xy
        ax.fill(x,y,facecolor="#e4e5e1",edgecolor="#8f9692",linewidth=.45,zorder=1)
    elif hasattr(poly,"geoms"):
        for part in poly.geoms:draw(part)
land=json.loads(raw)
for feature in land["features"]:
    geom=shape(feature["geometry"])
    if geom.intersects(region):draw(geom.intersection(region))
ax.scatter(g.longitude,g.latitude,s=11,color="#285b79",alpha=.85,zorder=3,label="Selected grid centres (n=200)")
ax.set_xlim(-9,3);ax.set_ylim(49,61)
ax.set_xlabel("Longitude (°)");ax.set_ylabel("Latitude (°)");ax.set_aspect(1/np.cos(np.deg2rad(g.latitude.mean())))
ax.legend(loc="upper right",frameon=False,fontsize=8)
ax.set_title("Study domain in Great Britain")
fig.text(.5,.015,"Coastline: Natural Earth v5.1.2 (public domain).",ha="center",fontsize=8)
save(fig,"Figure_S1_grid_centres")
fig,ax=plt.subplots(figsize=(8,5));ax.axis("off")
def node(x,y,label):
    ax.text(x,y,label,ha="center",va="center",transform=ax.transAxes,bbox={"boxstyle":"round,pad=.55","facecolor":"#edf3f6","edgecolor":"#7998a8"})
def arrow(x1,y1,x2,y2):
    ax.annotate("",xy=(x2,y2),xytext=(x1,y1),xycoords="axes fraction",arrowprops={"arrowstyle":"->","color":"0.35"})
node(.5,.87,"85,336 pedestrian casualties\nwithin frozen cohort")
node(.5,.62,"82,037 unique pedestrian collisions\n200 selected grids, 2021–2025")
node(.20,.30,"25,529 KSI\ncollisions")
node(.50,.30,"56,508 non-KSI\ncollisions")
node(.80,.30,"65,026 collisions\nexcluding 2022")
arrow(.5,.79,.5,.70)
for x in [.20,.50,.80]:arrow(.5,.54,x,.39)
ax.text(.35,.15,"Mutually exclusive outcomes",ha="center",transform=ax.transAxes,fontsize=9)
ax.text(.80,.15,"Temporal sensitivity",ha="center",transform=ax.transAxes,fontsize=9)
ax.text(.5,.025,"Frozen cohort only; upstream national exclusions are not represented.",ha="center",transform=ax.transAxes,fontsize=8)
save(fig,"Figure_S2_cohort")
(P/"map_source.json").write_text(json.dumps({"url":url,"sha256":hashlib.sha256(raw).hexdigest(),"license":"Natural Earth public domain"},indent=2))
s.query("period in ['all','exclude2022'] and subset=='all' and outcome=='all'").to_csv(P/"category_support.csv",index=False)
audit=[{"file":x.name,"sha256":hashlib.sha256(x.read_bytes()).hexdigest(),"bytes":x.stat().st_size} for x in sorted(P.iterdir())]
(P/"manifest.json").write_text(json.dumps({"files":audit,"notes":["Figures use verified initial month artifacts; expanded specification curve is separate.","Filled forest markers indicate within-model/contrast-family Holm p<0.05; open otherwise. No significance encoding for descriptive or simulated charts.","Study map uses pinned Natural Earth v5.1.2 land geometry; source hash recorded.","Cohort diagram distinguishes mutually exclusive outcomes from a parallel temporal sensitivity; not a national screening flow."]},indent=2))
print("Generated",len(audit),"files")
