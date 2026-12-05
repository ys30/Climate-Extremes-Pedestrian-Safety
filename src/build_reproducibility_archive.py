import hashlib,json,shutil,subprocess,sys
from pathlib import Path
from collections import Counter
import pandas as pd
root=Path("reproducibility");root.mkdir(exist_ok=True)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
m=json.loads(Path("cohort_archive_manifest.json").read_text())
assert len(m["monthly"])==60
for r in m["monthly"]:assert digest(Path(r["file"]))==r["sha256"]
assert digest(Path("climate_c5.json"))==m["baseline_sha256"]
b=json.loads(Path("climate_c5.json").read_text())
assert b["reference"]=="1991-2020" and len(b["grids"])==200 and not b["errors"]
g={tuple(x["grid"]) for x in b["grids"]}
assert len(g)==200
for y,n in [(2021,14450),(2022,17011),(2023,16705),(2024,16657),(2025,17214)]:
    seen=set();total=0
    for k in range(10):
        stem=f"occurrence_o4_{y}_{k:02d}"
        p=Path("parts")/(stem+".csv.gz")
        a=json.loads((Path("parts")/(stem+".json")).read_text())
        assert a["year"]==y and a["batch"]==k and digest(p)==a["panel_sha256"]
        cells={tuple(x) for x in a["grids"]}
        assert len(cells)==20 and not seen&cells
        seen|=cells
        d=pd.read_csv(p)
        assert len(d)==a["hours"] and d["count"].sum()==a["collisions"] and d.ksi_count.sum()==a["ksi_collisions"]
        total+=a["collisions"]
    assert seen==g and total==n
e=json.loads(Path("occurrence_events.json").read_text())
assert len(e)==82037 and sum(x["any_ksi"] for x in e)==25529 and sum(x["pedestrian_casualties"] for x in e)==85336
# Preserve individual-level inputs separately for redistribution/licence review.
for p in ["cohorts","parts","climate_c5.json","cohort_archive_manifest.json","occurrence_events.json","occurrence_audit.json"]:
    src=Path(p);dst=root/"inputs"/p
    dst.parent.mkdir(parents=True,exist_ok=True)
    if src.is_dir():shutil.copytree(src,dst,dirs_exist_ok=True)
    else:shutil.copy2(src,dst)
for p in ["src","results","docs","paper",".github/workflows"]:
    shutil.copytree(p,root/"repository"/p,dirs_exist_ok=True)
shutil.copytree("submission",root/"submission",dirs_exist_ok=True)
shutil.copytree("verified_bibliography",root/"bibliography",dirs_exist_ok=True)
(root/"environment").mkdir(exist_ok=True)
(root/"environment"/"pip-freeze.txt").write_text(subprocess.check_output([sys.executable,"-m","pip","freeze"],text=True))
(root/"environment"/"python.txt").write_text(sys.version+"\n")
(root/"environment"/"repository_commit.txt").write_text(subprocess.check_output(["git","rev-parse","HEAD"],text=True))
(root/"README.txt").write_text("Candidate reproducibility archive. Inputs are for author review; confirm STATS19 and meteorological redistribution terms and privacy before public deposit. Environment records the archive validation environment, not the exact original environment of every historical fit. Original raw source CSVs and raw hourly API responses are not included. See repository/docs and paper for specifications.\n")
files=[{"path":str(p.relative_to(root)),"bytes":p.stat().st_size,"sha256":digest(p)} for p in sorted(root.rglob("*")) if p.is_file()]
(root/"SHA256_manifest.json").write_text(json.dumps(files,indent=2))
print(json.dumps({"files":len(files),"bytes":sum(x["bytes"] for x in files),"cohort_months":60,"panel_batches":50,"grids":200,"collisions":len(e)},indent=2))
