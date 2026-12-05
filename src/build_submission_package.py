import re,hashlib,json,shutil
from pathlib import Path
P=Path("paper"); O=Path("submission");O.mkdir(exist_ok=True)
s=(P/"manuscript_v5.md").read_text()
t=(P/"tables_and_captions_v10_7.md").read_text()
si=(P/"supplementary_information_v2.md").read_text()
refs=s.split("## References",1)[1].split("## Declarations",1)[0]
assert [int(x) for x in re.findall(r"^\\[(\\d+)\\]",refs,re.M)]==list(range(1,28))
assert "82,037" in s and "80,755" in s
# Keep manuscript tables editable and insert figures after captions, not as flattened screenshots.
t=re.sub(r"^# .*\n","",t,count=1)
figs=["fig1_three_outcomes","fig2_temporal_replication","fig3_spatial_robustness","fig4_annual_heterogeneity","figS1_study_area","figS2_cohort_flow"]
for i,name in enumerate(figs):
    path=P/"figures"/(name+".png")
    assert path.is_file() and path.stat().st_size>0,path
    label=str(i+1) if i<4 else "S"+str(i-3)
    pattern=r"(^\\*\\*Figure "+label+r"\\..*$)"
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
(O/"supplement.md").write_text(si.replace("../results/","results/"))
(O/"README.txt").write_text("Working submission package; not submission-ready. Reference metadata, author declarations, journal-specific requirements, figure visual inspection and permanent input deposit require completion.\n")
