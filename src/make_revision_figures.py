from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
R=Path("results"); O=Path("paper/figures"); O.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none","savefig.dpi":300})
main=pd.read_csv(R/"c5_three_outcomes_main_verified.csv")
occ=pd.read_csv(R/"occurrence_o5_verified.csv")
hac=pd.read_csv(R/"occurrence_o5_spatial_hac_verified.csv")
het=pd.read_csv(R/"occurrence_o5_heterogeneity_verified.csv")
assert len(main)==27 and len(occ)==384 and len(hac)==144 and len(het)==18
assert not main.duplicated(["outcome","term"]).any()
labels={"temp5":"Temperature (+5 °C)","hot":"Local hot extreme","cold":"Local cold extreme","wind5":"Wind (+5 m/s)","wind_ext":"Local wind extreme","wet_r01":"Precipitation 0–1 h","wet_r13":"Precipitation 1–3 h","wet_r36":"Precipitation 3–6 h","wet_r624":"Precipitation 6–24 h"}
order=list(labels)
colors=["#0072B2","#D55E00","#009E73"]
def save(fig,name):
    for ext in ("pdf","png","svg"):fig.savefig(O/f"{name}.{ext}",bbox_inches="tight")
    plt.close(fig)
fig,axs=plt.subplots(1,3,figsize=(12,5.6),sharey=True,sharex=True,layout="constrained")
for ax,(out,title),color in zip(axs,[("all_collision","All collisions (IRR)"),("ksi_collision","KSI collisions (IRR)"),("casualty_ksi","Conditional severity (OR)")],colors):
    q=main[main.outcome.eq(out)].set_index("term").loc[order]
    y=np.arange(len(q))
    ax.errorbar(q.ratio,y,xerr=[q.ratio-q.lo,q.hi-q.ratio],fmt="none",ecolor=color,capsize=2)
    for yi,(_,r) in zip(y,q.iterrows()):
        ax.plot(r.ratio,yi,"o",color=color,markerfacecolor=color if r.holm_all_p<.05 else "white",markersize=5)
    ax.axvline(1,color=".5",ls="--",lw=.8)
    ax.set_title(title);ax.set_xlabel("Ratio (95% CI)")
    ax.set_yticks(y,[labels[k] for k in order]);ax.set_xscale("linear")
    assert q.lo.min()>=.84 and q.hi.max()<=1.19, "Do not clip confidence intervals";ax.set_xlim(.84,1.19);ax.set_xticks([.85,.95,1.05,1.15]);ax.xaxis.set_major_formatter(ScalarFormatter())
axs[0].invert_yaxis()
fig.suptitle("Filled markers: Holm-adjusted p < 0.05; intervals are pointwise 95% CIs",fontsize=10)
save(fig,"fig1_three_outcomes")
fig,ax=plt.subplots(figsize=(6.8,4.3),layout="constrained")
periods=["2021","2022","2023","2024","2025","external","prospective","all"]
q=occ[occ.term.eq("wet_r01")].set_index("model").loc[[p+":all:binary" for p in periods]]
y=np.arange(len(q))
ax.errorbar(q.IRR,y,xerr=[q.IRR-q.lo,q.hi-q.IRR],fmt="none",ecolor=colors[0],capsize=3)
for yi,(_,r) in zip(y,q.iterrows()):ax.plot(r.IRR,yi,"o",color=colors[0],markerfacecolor=colors[0] if r.holm_all_p<.05 else "white")
ax.set_yticks(y,["2021","2022","2023","2024","2025","Exclude 2022","2024–2025","All years"]);ax.invert_yaxis();ax.axvline(1,color=".5",ls="--");ax.set_xlabel("Preceding completed-hour precipitation IRR (95% CI)")
save(fig,"fig2_temporal_replication")
fig,axs=plt.subplots(1,2,figsize=(8.4,3.4),sharey=True,sharex=True,layout="constrained")
for ax,model,title in zip(axs,["all:all","external:all"],["All years","Exclude 2022"]):
    q=hac[hac.model.eq(model)&hac.term.eq("wet_r01")].sort_values("bandwidth_km")
    assert len(q)==4 and q.valid.all()
    y=np.arange(4);ax.errorbar(q.IRR,y,xerr=[q.IRR-q.lo,q.hi-q.IRR],fmt="none",ecolor=colors[0],capsize=3)
    for yi,(_,r) in zip(y,q.iterrows()):ax.plot(r.IRR,yi,"o",color=colors[0],markerfacecolor=colors[0] if r.holm_p<.05 else "white")
    ax.set_title(title);ax.axvline(1,color=".5",ls="--");ax.set_xlabel("IRR (95% CI)");ax.set_yticks(y,["Grid cluster","50 km","100 km","200 km"])
axs[0].invert_yaxis()
save(fig,"fig3_spatial_robustness")
fig,axs=plt.subplots(1,2,figsize=(8.5,3.8),sharex=True,layout="constrained")
for ax,term,title in zip(axs,["wind5","temp5"],["Wind (+5 m/s)","Temperature (+5 °C)"]):
    for outcome,color,label in [("all",colors[0],"All collisions"),("ksi_collision",colors[1],"KSI collisions")]:
        q=occ[occ.term.eq(term)].set_index("model").loc[[str(y)+":"+outcome+":binary" for y in range(2021,2026)]]
        ax.errorbar(np.arange(2021,2026)+(-.08 if outcome=="all" else .08),q.IRR,yerr=[q.IRR-q.lo,q.hi-q.IRR],fmt="o-",color=color,capsize=2,label=label)
    ax.axhline(1,color=".5",ls="--");ax.set_title(title);ax.set_xticks(range(2021,2026));ax.set_ylabel("IRR (95% CI)")
axs[0].legend(frameon=False,fontsize=8)
save(fig,"fig4_annual_heterogeneity")
print("Generated",len(list(O.glob("*"))),"figure files")
