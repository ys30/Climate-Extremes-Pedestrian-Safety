from pathlib import Path
import json,hashlib
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out=Path("revision_v14_outputs");out.mkdir(exist_ok=True)
sources=["revision_timing_models.csv","revision_dose_terms.csv","revision_future_dose_terms.csv","revision_future_dose_contrasts.csv","revision_station_regression.csv"]
manifest={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in sources}
t,d,f,c,s=[pd.read_csv(p) for p in sources]
def save_table(q,name):
    assert not q.empty,name
    q.to_csv(out/(name+".csv"),index=False)
    return q
def forest(q,labels,name):
    assert q[["IRR","lo","hi"]].notna().all().all()
    fig,ax=plt.subplots(figsize=(7,max(3,.42*len(q)+1.2)))
    y=np.arange(len(q))[::-1]
    ax.errorbar(q.IRR,y,xerr=[q.IRR-q.lo,q.hi-q.IRR],fmt="o",color="#234e70",capsize=3)
    ax.axvline(1,color="0.45",linestyle="--")
    ax.set_yticks(y,labels);ax.set_xlabel("Incidence rate ratio (95% CI)")
    ax.set_xscale("log");fig.tight_layout()
    for ext in ["pdf","png"]:fig.savefig(out/(name+"."+ext),dpi=300)
    plt.close(fig)
a=save_table(t[t.model.isin(["all:all:M2_disjoint","exclude2022:all:M2_disjoint"]) & t.covariance.eq("week") & t.term.str.startswith("wet_")],"table_timing")
forest(a,[f"{m.split(':')[0]} | {k}" for m,k in zip(a.model,a.term)],"fig_timing")
for q in [d,f]:
    assert {"period","outcome","spec","covariance","term","IRR","lo","hi"}.issubset(q.columns)
b=save_table(f[f.period.isin(["all","exclude2022"]) & f.outcome.eq("all") & f.spec.eq("category") & f.covariance.eq("week") & f.term.str.startswith("rain_",na=False)],"table_dose_adjusted_future")
forest(b,[f"{p} | {k}" for p,k in zip(b.period,b.term)],"fig_dose")
save_table(c[c.covariance.eq("week")],"table_current_future_contrasts")
e=save_table(s[s.covariance.eq("week") & s.term.isin(["wet_same","wet_station"]) & (s.km.eq(30)|s.model.eq("S0_full_ERA5"))],"table_station_exploratory")
forest(e,[f"{o} | {m}" for o,m in zip(e.outcome,e.model)],"fig_station_exploratory")
(out/"manifest.json").write_text(json.dumps({"input_sha256":manifest,"note":"Station comparison is exploratory due to unresolved condition-3 semantics; estimates are not causal effects. CIs are pointwise."},indent=2))
print(a.to_string(index=False));print(b.to_string(index=False));print(e.to_string(index=False))
