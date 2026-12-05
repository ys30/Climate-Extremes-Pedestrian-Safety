import hashlib,json,shutil,subprocess,sys
from pathlib import Path
import pandas as pd
import numpy as np
a=Path("archive")
m=json.loads((a/"SHA256_manifest.json").read_text())
for r in m:
    p=a/r["path"]
    assert p.stat().st_size==r["bytes"] and hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"],str(p)
for p in (a/"inputs").iterdir():
    if p.is_dir():shutil.copytree(p,p.name,dirs_exist_ok=True)
    else:shutil.copy2(p,p.name)
# Fit only the frozen three principal specifications with the original algorithms.
subprocess.run([sys.executable,"src/replay_main_occurrence.py"],check=True)
subprocess.run([sys.executable,"src/replay_main_severity.py"],check=True)
o=json.loads(Path("occurrence_o5.json").read_text())["models"]
s=json.loads(Path("c5_severity_disjoint_rain.json").read_text())["models"]
ref=pd.read_csv(a/"repository/results/c5_three_outcomes_main_verified.csv")
assert len(ref)==27
out=[]
for r in ref.itertuples():
    if r.outcome=="all_collision":
        model=o["all:all:binary"]; n=model["collisions"]; vals=model["terms"][r.term];ratio=vals["IRR"]
    elif r.outcome=="ksi_collision":
        model=o["all:ksi_collision:binary"];n=model["collisions"];vals=model["terms"][r.term];ratio=vals["IRR"]
    else:
        assert r.outcome=="casualty_ksi"
        model=s["all:binary"];n=model["n"];vals=model["terms"][r.term];ratio=vals["OR"]
    assert n==r.n
    for key,v in {"ratio":ratio,"lo":vals["lo"],"hi":vals["hi"],"p":vals["p"],"holm_all_p":vals["holm_all_p"],"holm_rain_p":vals.get("holm_rain_p",np.nan)}.items():
        old=getattr(r,key)
        if pd.isna(old) and pd.isna(v):continue
        delta=abs(v-old)
        out.append(dict(outcome=r.outcome,term=r.term,metric=key,original=old,recomputed=v,abs_delta=delta,passed=bool(np.isclose(v,old,rtol=1e-5,atol=1e-7))))
d=pd.DataFrame(out)
d.to_csv("replay_comparison.csv",index=False)
print(json.dumps({"archive_files_verified":len(m),"comparisons":len(d),"max_abs_delta":float(d.abs_delta.max()),"passed":int(d.passed.sum())},indent=2))
assert d.passed.all()
