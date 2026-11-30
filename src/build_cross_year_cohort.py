import argparse,json,hashlib
from pathlib import Path
from datetime import datetime
from collections import Counter
import match_era5_pilot as m

def main():
    p=argparse.ArgumentParser();p.add_argument("--month",type=int,required=True);p.add_argument("--year",type=int,required=True,choices=[2021,2023,2024,2025]);a=p.parse_args()
    def offline(*args,**kwargs):raise RuntimeError("Cache miss: network disabled during cohort reconstruction")
    m.urllib.request.urlopen=offline
    events=json.loads(Path("work/events.json").read_text())
    manifest=json.loads(Path("pilot_manifest.json").read_text())
    summary=json.loads(Path("match_summary.json").read_text())
    assert manifest["year"]==summary["year"]==a.year and manifest["month"]==summary["month"]==a.month
    assert not summary["errors"] and summary["selected_cells"]==summary["candidate_cells"]
    assert len(events)==manifest["january_eligible"]==summary["eligible"]==summary["matched"]
    assert summary["matched"]>0
    cache={};rows=[]
    for e in events:
        g=m.cell(e)
        if g not in cache:cache[g]=m.fetch(g,a.month,a.year)[:2]
        d,idx=cache[g];r=m.match(e,d,idx)
        assert r is not None
        dt=datetime.fromisoformat(e["utc"])
        r.update(e["controls"])
        r.update(collision=e["collision"],casualty=e["casualty"],year=a.year,month=a.month,utc_month=dt.month,utc_hour=dt.hour,local_hour=dt.astimezone(__import__("zoneinfo").ZoneInfo("Europe/London")).hour,weekend=int(dt.astimezone(__import__("zoneinfo").ZoneInfo("Europe/London")).weekday()>=5),grid_lat=d["latitude"],grid_lon=d["longitude"])
        rows.append(r)
    assert len({(r["collision"],r["casualty"]) for r in rows})==len(rows)
    assert len(rows)==summary["matched"] and sum(r["ksi"] for r in rows)==manifest["ksi"]
    for code,label in [("1","urban"),("2","rural")]:
        group=[r for r in rows if str(r["rural"])==code]
        expected=summary["descriptive_by_group"][code]
        assert len(group)==expected["n"]
        assert sum(r["ksi"] for r in group)==expected["ksi"]
        assert sum(r["precipitation_1h"]>=0.1 for r in group)==expected["rain_ge_0_1mm_1h"]
    path=Path(f"cohort_{a.year}_{a.month:02}.json")
    path.write_text(json.dumps(rows,allow_nan=False,separators=(",",":")))
    print(json.dumps(dict(year=a.year,month=a.month,n=len(rows),ksi=sum(r["ksi"] for r in rows),grids=len(cache),sha256=hashlib.sha256(path.read_bytes()).hexdigest())))
if __name__=="__main__":main()
