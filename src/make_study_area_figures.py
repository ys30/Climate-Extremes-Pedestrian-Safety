import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import cartopy.crs as ccrs
import cartopy.feature as cfeature
O=Path("paper/figures");O.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","pdf.fonttype":42,"svg.fonttype":"none","savefig.dpi":300})
def save(fig,name):
    for ext in ("pdf","svg","png"):fig.savefig(O/f"{name}.{ext}",bbox_inches="tight")
    plt.close(fig)
b=json.loads(Path("climate_c5.json").read_text())
assert b["reference"]=="1991-2020" and len(b["grids"])==200
grids={tuple(g["grid"]) for g in b["grids"]}
assert len(grids)==200
e=pd.DataFrame(json.loads(Path("occurrence_events.json").read_text()))
assert len(e)==82037 and e.any_ksi.sum()==25529 and e.pedestrian_casualties.sum()==85336
assert not e.duplicated(["year","collision"]).any()
e["grid"]=e.grid.map(tuple)
assert set(e.grid)<=grids
counts=e.groupby("grid").size().to_dict()
xy=pd.DataFrame([{"lat":g[0],"lon":g[1],"collisions":counts.get(g,0)} for g in sorted(grids)])
assert xy.collisions.sum()==82037
xy.to_csv("paper/figures/study_area_grid_counts.csv",index=False)
fig=plt.figure(figsize=(6,7))
ax=fig.add_subplot(111,projection=ccrs.TransverseMercator(central_longitude=-2,central_latitude=54))
ax.set_extent([-8.5,2.5,49.5,60.9],crs=ccrs.PlateCarree())
ax.add_feature(cfeature.LAND.with_scale("50m"),facecolor="#eeeeeb")
ax.coastlines(resolution="50m",linewidth=.55,color="#777777")
ax.add_feature(cfeature.BORDERS.with_scale("50m"),linewidth=.4,edgecolor="#999999")
gl=ax.gridlines(draw_labels=True,linewidth=.35,color="#aaaaaa",alpha=.7,linestyle=":")
gl.top_labels=False;gl.right_labels=False
for r in xy.itertuples():
    ax.add_patch(Rectangle((r.lon-.125,r.lat-.125),.25,.25,transform=ccrs.PlateCarree(),facecolor="none",edgecolor="#0072B2",linewidth=.45,alpha=.6))
p=ax.scatter(xy.lon,xy.lat,c=np.log10(xy.collisions+1),s=14,cmap="viridis",transform=ccrs.PlateCarree(),zorder=5)
cb=fig.colorbar(p,ax=ax,orientation="horizontal",pad=.07,shrink=.8)
ticks=[0,10,100,1000,10000];ticks=[t for t in ticks if t<=xy.collisions.max()]
cb.set_ticks(np.log10(np.array(ticks)+1));cb.set_ticklabels([str(t) for t in ticks]);cb.set_label("Recorded pedestrian collisions per grid, 2021–2025 (log scale)")
ax.set_title("Fixed 200-cell ERA5 study domain",pad=12)
save(fig,"figS1_study_area")
# Flow totals are independently checked against the frozen event and cohort archives.
from collections import Counter
files=sorted(Path("cohorts").glob("cohort_*.json"))
assert len(files)==60
rows=[r for f in files for r in json.loads(f.read_text())]
assert len(rows)==94367
c=pd.DataFrame([r for r in rows if (r["grid_lat"],r["grid_lon"]) in grids])
assert len(c)==85336
age=pd.to_numeric(c.age_of_casualty,errors="coerce")
speed=pd.to_numeric(c.speed_limit,errors="coerce")
masks={"area":c.rural.astype(str).isin(["1","2"]),"age":age.between(0,110),"sex":c.sex_of_casualty.astype(str).isin(["1","2"]),"speed":speed.isin([20,30,40,50,60,70]),"road":c.road_type.astype(str).isin(["1","2","3","6","7"]),"light":c.light_conditions.astype(str).isin(["1","4","5","6","7"])}
keep=pd.Series(True,index=c.index);excluded={}
for k,v in masks.items():
    excluded[k]=int((keep&~v).sum());keep &= v
assert keep.sum()==80755 and c.loc[keep,"ksi"].sum()==25355
assert sum(excluded.values())==4581
fig,ax=plt.subplots(figsize=(8,6.5));ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis("off")
def box(x,y,t,color="#edf4f8"):
    ax.text(x,y,t,ha="center",va="center",fontsize=10,bbox=dict(boxstyle="round,pad=.65",facecolor=color,edgecolor="#607080",linewidth=.8))
def arrow(x1,y1,x2,y2):
    ax.annotate("",xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle="->",color="#607080",lw=1.1))
box(.5,.93,"STATS19 pedestrian casualties, 2021–2025\nn = 94,398")
arrow(.5,.885,.5,.815);ax.text(.52,.85,"31 not matched",fontsize=9)
box(.5,.77,"Weather-matched casualties\nn = 94,367")
arrow(.5,.725,.5,.655);ax.text(.52,.69,"9,031 outside fixed C5 domain",fontsize=9)
box(.5,.61,"Fixed 200-grid domain\n85,336 casualties")
arrow(.46,.555,.25,.44);arrow(.54,.555,.75,.44)
box(.25,.38,"82,037 unique collisions\nAll-collision frequency")
box(.75,.38,"80,755 complete-case casualties\nConditional injury severity")
ax.text(.76,.49,"4,581 covariate exclusions",ha="center",fontsize=9)
arrow(.25,.32,.25,.19);arrow(.75,.32,.75,.19)
box(.25,.13,"25,529 KSI collisions\nKSI collision frequency","#f9efe4")
box(.75,.13,"25,355 recorded KSI casualties\nBinary outcome subset","#f9efe4")
ax.text(.5,.025,"Collision and casualty counts represent different units; KSI subsets are not additional records.",ha="center",fontsize=8)
save(fig,"figS2_cohort_flow")
Path("paper/figures/cohort_flow_audit.json").write_text(json.dumps({"raw":94398,"matched":len(rows),"c5":len(c),"collisions":len(e),"ksi_collisions":int(e.any_ksi.sum()),"complete_cases":int(keep.sum()),"ksi_casualties":int(c.loc[keep,"ksi"].sum()),"exclusions":excluded},indent=2))
print("Generated two supplemental figures (six publication files); validated 200 grids and cohort totals.")
