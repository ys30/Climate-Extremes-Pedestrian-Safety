from pathlib import Path
import json,shutil,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.stats.multitest import multipletests

def integrate(P,I,check):
    E=P/"Evidence";F=P/"Figures";T=P/"Tables"
    A=I/"ea_agreement";R=I/"ea_regression"
    a=json.loads((A/"manifest.json").read_text());r=json.loads((R/"manifest.json").read_text())
    check("EA provenance",a["panel_sha256"]==r["panel_sha256"] and a["matched_sha256"]==r["matched_sha256"])
    for folder,src in [("ea_agreement",A),("ea_regression",R)]:
        dst=E/folder;dst.mkdir(exist_ok=True)
        for x in src.iterdir():
            if x.is_file() and x.suffix in [".csv",".json"]:shutil.copy2(x,dst/x.name)
    q=pd.read_csv(R/"terms.csv");audit=pd.read_csv(R/"audit.csv");c=pd.read_csv(R/"paired_contrasts.csv")
    check("112 valid EA covariances",len(audit)==112 and audit.valid.all() and audit.status.eq("fitted").all())
    check("48 paired contrasts",len(c)==48)
    c["holm_thresholds"]=c.groupby(["radius","outcome","covariance"]).p.transform(lambda x:multipletests(x,method="holm")[1])
    c.to_csv(T/"Table_S4_EA_paired_contrasts.csv",index=False)
    z=q.query("radius==20 and outcome=='all' and covariance=='month' and term=='wet_same'").copy()
    check("8 same sample estimates",len(z)==8 and z.events.eq(6613).all() and z.hours.eq(26387).all())
    check("four positive gauge coefficients",z[z['sample'].eq('S2')].holm_p.lt(.05).sum()==4)
    main=c.query("radius==20 and outcome=='all' and covariance=='month' and threshold==0.1").iloc[0]
    check("paired Holm result",np.isclose(main.holm_thresholds,.077852,atol=2e-6))
    w=pd.read_csv(A/"threshold_agreement.csv").query("radius==20").sort_values("threshold")
    check("paired wet counts",w.n.eq(27914).all() and w.era_wet.tolist()==[7788,4751,2341,996] and w.gauge_wet.tolist()==[3581,3411,1742,1089])
    fig,axs=plt.subplots(1,2,figsize=(10,4.2))
    xx=np.arange(4)
    for i,(key,label,color) in enumerate([("era_wet","ERA5","#397eaa"),("gauge_wet","EA gauge","#27896c")]):
        axs[0].bar(xx+(i-.5)*.35,100*w[key]/w.n,width=.35,label=label,color=color)
    axs[0].set_xticks(xx,["0.1","0.2","0.5","1.0"]);axs[0].set_xlabel("Threshold (mm/h)");axs[0].set_ylabel("Wet matched hours (%)");axs[0].legend(frameon=False)
    for i,(sample,label,color) in enumerate([("S1","ERA5","#397eaa"),("S2","EA gauge","#27896c")]):
        v=z[z["sample"].eq(sample)].sort_values("threshold")
        for k,(_,b) in enumerate(v.iterrows()):
            axs[1].errorbar(b.IRR,k+(i-.5)*.24,xerr=[[b.IRR-b.lo],[b.hi-b.IRR]],fmt="o",color=color,mfc=color if b.holm_p<.05 else "white",capsize=3,label=label if k==0 else None)
    axs[1].set_yticks(xx,["0.1","0.2","0.5","1.0"]);axs[1].invert_yaxis();axs[1].axvline(1,color=".5",ls="--");axs[1].set_xlabel("IRR (95% CI)");axs[1].set_ylabel("Threshold (mm/h)");axs[1].legend(frameon=False)
    for ax in axs:ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    for ext in ["png","pdf"]:fig.savefig(F/("Figure_7_EA_validation."+ext),dpi=300,bbox_inches="tight")
    plt.close(fig)
    z.to_csv(T/"Table_S3_EA_same_sample.csv",index=False)
    text=Path("manuscript/V18_3_gauge_validation_results.md").read_text()
    def sec(n,end):return text.split("## "+n+"\n",1)[1].split("## "+end,1)[0].strip()
    body=(P/"Manuscript.md").read_text()
    body=body.replace("## Results","### Gauge observation sensitivity\n"+sec("Methods","Results")+"\n\n## Results",1)
    body=body.replace("## Discussion","### Gauge observation sensitivity\n"+sec("Results","Discussion")+"\n\n## Discussion",1)
    body=body.replace("Independent UK gauge validation remains outstanding. The earlier NOAA comparison is exploratory because precipitation accumulation encoding was unresolved. This limits inference about meteorological measurement error.",sec("Discussion","Evidence")+" The earlier NOAA comparison remains exploratory because its accumulation encoding was unresolved.")
    anchor="Conditional expected-count experiments illustrated"
    check("abstract EA insertion anchor",body.count(anchor)==1)
    body=body.replace(anchor,"In a 2024 subset of 6,613 collisions, gauge substitution yielded positive binary associations across four thresholds, with lower wet-hour frequency than ERA5 at 0.1 mm. "+anchor,1)
    body=body.replace("Filled forest markers indicate", "![Figure 7. Gauge comparison in 2024: paired wet-hour fractions and same-sample binary IRRs at 20 km.](Figures/Figure_7_EA_validation.png)\n\nFilled forest markers indicate",1)
    body=body.replace("Environment Agency Hydrology service (https://environment.data.gov.uk/hydrology/doc/reference)","Environment Agency Hydrology service [14]")
    body+="\n\n[14] Environment Agency. Hydrology data API reference. https://environment.data.gov.uk/hydrology/doc/reference\n"
    (P/"Manuscript.md").write_text(body)
    supp=(P/"Supplementary_Materials.md").read_text().replace("the independent gauge comparison is not completed.","the 2024 gauge comparison is reported in the main text and the EA evidence tables.")
    supp+="\n\n## Gauge observation sensitivity\nTables S3 and S4 provide matched estimates and paired source contrasts. Full radius/outcome/covariance results, station eligibility and quality flags are in Evidence. Holm correction for paired contrasts is across four thresholds within each radius, outcome and covariance, not globally.\n"
    (P/"Supplementary_Materials.md").write_text(supp)
    response=(P/"Response_to_Reviewers.md").read_text()
    start=response.index("### R1.2 ");end=response.index("### R1 minor 1",start)
    response=response[:start]+"""### R1.2 Independent rainfall validation and police proxies
**Concern:** Replace unresolved NOAA comparison with appropriate UK observations and evaluate police records.
**Response:** We completed a 2024 EA gauge comparison using 88 stations within 20 km, with 27,914 paired hours and 6,613 collisions in complete strata. At 0.1 mm, wet-hour fractions were 27.90% versus 12.83%; same-sample ERA5 and gauge IRRs were 1.069 and 1.309. All four gauge binary estimates survived within-fit Holm adjustment; the paired source contrast at 0.1 mm was nominally significant but not after four-threshold Holm adjustment with month covariance. Police proxies remain collision-only evidence. Gauge timestamp endpoint semantics, multi-year and national coverage remain unresolved.
**Location:** Methods and Results, Gauge observation sensitivity; Figure 7; Tables S3–S4.
**Status:** partial; actual local observation comparison complete, broader validation pending.

"""+response[end:]
    response=response.replace("Independent UK gauge validation remains outstanding;","A 2024 UK gauge comparison is complete; multi-year and exact quarter-hour timestamp validation remain outstanding;").replace("The independent UK gauge request remains unresolved.","The 2024 EA comparison and replacement regression are complete; multi-year coverage and exact quarter-hour semantics remain unresolved.").replace("The independent gauge question remains open.","The 2024 gauge comparison supports exposure-definition sensitivity, not a definitive ERA5 error estimate.").replace("gauge validation outstanding","multi-year gauge validation outstanding")
    (P/"Response_to_Reviewers.md").write_text(response)
    cover=(P/"Cover_Letter.md").read_text().replace("The independent UK gauge validation remains outstanding.","We also completed a 2024 local gauge comparison and same-sample replacement regression. Broader multi-year validation and exact quarter-hour timestamp semantics remain unresolved.")
    (P/"Cover_Letter.md").write_text(cover)
    (P/"README.txt").write_text((P/"README.txt").read_text().replace("V18.1","V18.3").replace("independent UK gauge validation,","multi-year gauge validation and exact quarter-hour timestamp semantics,"))
    print("EA integrated, 56 fits, 112 covariance estimates, 48 contrasts")
