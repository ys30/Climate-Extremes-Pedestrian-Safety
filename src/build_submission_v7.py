import re,hashlib,json,shutil
from pathlib import Path
P=Path("paper"); O=Path("submission");O.mkdir(exist_ok=True)
s=Path("verified_bibliography/manuscript_v7.md").read_text()
s=s.replace("The association persisted after excluding 2022 (IRR 1.065, 95% CI 1.023–1.110) and under all four five-year spatial covariance specifications.", "The association persisted after excluding 2022 under grid-cluster inference (IRR 1.065, 95% CI 1.023–1.110) and under all four pooled five-year spatial covariance specifications.")
s=s.replace("The final annual STATS19 [8] collision and casualty datasets", "The annual STATS19 [8] collision and casualty datasets").replace("Records with invalid or unknown values for required categorical covariates or age outside 0–110 were excluded.", "Records outside the specified covariate code sets or age range 0–110 were excluded; darkness with unknown lighting (code 7) was retained in the non-daylight category.").replace("particularly large winter estimates in 2024", "particularly large estimates in January, February and December 2024")
s=s.replace("## Abstract", "Author: [Author name]\n\nAffiliation: University of New Mexico, USA\n\nCorresponding author: [Author name; email pending]\n\n## Abstract",1)
s=s.replace("Author affiliations, contributions, funding, competing interests, ethics determination, data availability and AI-use disclosures must be confirmed by the authors before submission.", "### Funding\nThis research received no funding.\n\n### Author contributions\nThis is a sole-author study. A detailed contribution and AI-use statement will be confirmed by the author before submission.\n\n### Competing interests and ethics\n[Author confirmation required.]\n\n### Data availability\nThe analysis code and verified aggregate results are available at https://github.com/ys30/Climate-Extremes-Pedestrian-Safety. A validated candidate archive has been assembled; permanent deposit and redistribution review remain pending.")
assert "This research received no funding." in s and "Affiliation: University of New Mexico, USA" in s
(P/"manuscript_v7_reviewed.md").write_text(s)
t=(P/"tables_and_captions_v10_7.md").read_text()
si=(P/"supplementary_information_v2.md").read_text()
refs=s.split("## References",1)[1].split("## Declarations",1)[0]
assert [int(x) for x in re.findall(r"^\[(\d+)\]",refs,re.M)]==list(range(1,30))
assert "82,037" in s and "80,755" in s
# Keep manuscript tables editable and insert figures after captions, not as flattened screenshots.
t=re.sub(r"^# .*\n","",t,count=1)
figs=["fig1_three_outcomes","fig2_temporal_replication","fig3_spatial_robustness","fig4_annual_heterogeneity","figS1_study_area","figS2_cohort_flow"]
for i,name in enumerate(figs):
    path=P/"figures"/(name+".png")
    assert path.is_file() and path.stat().st_size>0,path
    label=str(i+1) if i<4 else "S"+str(i-3)
    pattern=r"(^\*\*Figure "+label+r"\..*$)"
    t,n=re.subn(pattern,lambda m:m[0]+"\n\n![]("+str(path)+"){width=95%}\n",t,flags=re.M)
    assert n==1,(name,n)
(O/"manuscript.md").write_text(s+"\n\n"+t)
(O/"supplement.md").write_text(si)
for n in ["cover_letter_draft.md","highlights.md"]:
    shutil.copyfile(P/n,O/n)
# Bundle all verified numerical sources rather than only the supplement links.
shutil.copytree("results",O/"results",dirs_exist_ok=True)
shutil.copytree(P/"figures",O/"figures",dirs_exist_ok=True)
# Fix supplement's relative links for the portable package.
(O/"supplement.md").write_text(si.replace("../results/","results/").replace("paper/manuscript_v5.md","manuscript.md"))
(O/"README.txt").write_text("Working submission package; not submission-ready. Reference metadata, author declarations, journal-specific requirements, figure visual inspection and permanent input deposit require completion.\n")
