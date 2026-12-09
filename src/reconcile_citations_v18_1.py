import re,json,html,hashlib
from pathlib import Path

def reconcile(body,source,evidence,check):
    source=Path(source); evidence=Path(evidence)
    records=json.loads((source/"bibliography_audit.json").read_text())
    raw=html.unescape((source/"bibliography_formatted.md").read_text())
    refs={int(n):v.strip() for n,v in re.findall(r"^\[(\d+)\]\s+([^\n]+)",raw,re.M)}
    check("29 historical references",set(refs)==set(range(1,30)))
    rec={int(x["number"]):x for x in records}
    check("historical audit coverage",set(rec)==set(refs))
    def replace(old,new):
        nonlocal body
        check("citation anchor "+old[:45],body.count(old)==1)
        body=body.replace(old,new,1)
    start=body.index("## Introduction\n")
    end=body.index("## Methods",start)
    body=body[:start]+"""## Introduction
Weather-related pedestrian injury severity and daily or lagged pedestrian collision associations have been studied previously [1,3]. Hourly time-stratified traffic casualty studies and matched-period road crash studies demonstrate the relevance of short-term precipitation linkage [4,5,13]; these broader road-user studies are not pedestrian-specific evidence. Weather also influences walking frequency and duration, with variation across cities and trip purposes [18,20]. Collision counts therefore cannot be equated with risk per walking trip.

Hourly accumulated precipitation is not instantaneous weather: the historical weather API timestamp denotes a completed preceding interval [12]. This study examines sensitivity to temporal alignment and intensity definitions using five years of recorded pedestrian collisions, symmetric timing contrasts and conditional expected-count experiments, without claiming that the design or hourly linkage is unprecedented.

"""+body[end:]
    replace("We retained the 200-grid domain selected using 2022 counts.","The retrospective analysis used police-recorded STATS19 collision and casualty data [8]. We retained the 200-grid domain selected using 2022 counts.")
    replace("Let h be the UTC hour containing the collision.","Hourly ERA5 meteorological fields [6,7] were retrieved through the Open-Meteo historical weather API [12], explicitly selecting ERA5, GMT, nearest cells, no elevation adjustment, and units of mm, degrees Celsius and m/s. The precipitation field is total precipitation including rain, showers and snow; it is not a liquid-rain-only field. Each timestamp labels the preceding completed hourly accumulation. Let h be the UTC hour containing the collision.")
    replace("Other covariates are temperature, hot/cold indicators, wind speed and extreme wind.","Other covariates were temperature per 5 °C, wind speed per 5 m/s, and hot, cold and extreme wind indicators using the corresponding 95th, 5th and 95th percentiles of a fixed 1991–2020 grid-specific climatology by UTC calendar month and hour.")
    replace("Use the exact conditional stratum score,","We applied a time-stratified conditional Poisson approach [10,11]. We used the exact conditional stratum score,")
    replace("Potential mechanisms include visibility, road friction, driver behaviour and pedestrian travel choices.","Potential mechanisms include visibility and road friction, which have been discussed in pedestrian weather-severity research [1], as well as driver behaviour and pedestrian travel choices.")
    replace("Consequently, neither causal per-trip effects nor prevented collision counts can be inferred.","If walking volume decreases during precipitation, as can occur in observational walking studies [18,20], a positive count association could understate the association per trip, conditional on other relevant factors. Neither the direction nor magnitude of the per-trip association can be established here. Consequently, neither causal per-trip effects nor prevented collision counts can be inferred.")
    pattern=r"\[(\d+(?:,\s*\d+)*)\]"
    mapping={}
    def renumber(m):
        old=[int(x) for x in m.group(1).split(",")]
        for n in old:
            check("source exists "+str(n),n in refs)
            if n not in mapping:mapping[n]=len(mapping)+1
        return "["+",".join(str(mapping[n]) for n in old)+"]"
    body=re.sub(pattern,renumber,body)
    check("expected retained source set",set(mapping)=={1,3,4,5,6,7,8,10,11,12,13,18,20})
    check("selected DOI records matched",all(rec[n]["status"]=="title_match_candidate" for n in mapping if n not in {8,12}))
    bibliography="\n\n".join(f"[{new}] {refs[old]}" for old,new in mapping.items())
    cited={int(x) for m in re.finditer(pattern,body) for x in m.group(1).split(",")}
    listed={int(x) for x in re.findall(r"^\[(\d+)\]",bibliography,re.M)}
    check("bidirectional citation coverage",cited==listed==set(range(1,len(mapping)+1)))
    check("no HTML entity residue","&amp;" not in bibliography)
    check("no uncited historical reference 24",24 not in mapping)
    evidence.mkdir(exist_ok=True)
    (evidence/"citation_mapping.json").write_text(json.dumps({"old_to_new":mapping,"omitted_old_ids":sorted(set(refs)-set(mapping)),"historical_source_sha256":hashlib.sha256((source/"bibliography_formatted.md").read_bytes()).hexdigest(),"scope":"Historical metadata candidates and scoped citation mapping; not independent full-text verification of every source."},indent=2))
    (evidence/"historical_bibliography_audit.json").write_text(json.dumps(records,indent=2,ensure_ascii=False))
    (evidence/"historical_bibliography_formatted.md").write_text(raw)
    print("CITATION MAP",json.dumps(mapping))
    return body+"\n\n## References\n\n"+bibliography+"\n"
