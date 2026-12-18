"""Build the plot inputs from frozen results and restore the previous vector panels."""
from pathlib import Path
import json,re,subprocess,tempfile
import pandas as pd,numpy as np
import fitz
from layout import BAD
for d in ['work','qa','figures','supplement']:Path(d).mkdir(exist_ok=True)
root=Path(__file__).resolve().parents[2]
def read(path):
 return json.loads((root/path).read_bytes())
def matches(x):
 if isinstance(x,dict):
  if x.get("support",{}).get("matched_contexts")==909:yield x
  for val in x.values():yield from matches(val)
x,=matches(read('results/20261128_external_euppollnet/eupolltrait_plant_identity_verified.json'))
d=pd.DataFrame(x['study_records']).sort_values('difference')
assert len(d)==18 and d.matched_contexts.sum()==909 and (d.difference>0).sum()==13
assert np.allclose(d.heterogeneric_gain-d.congeneric_gain,d.difference)
assert np.allclose([d.difference.mean(),d.difference.median(),np.average(d.difference,weights=d.matched_contexts)],[.09847112,.04193107,.03652267],atol=1e-7)
d.to_csv('FD_18_surveys.csv',index=False)
r=read('results/20261218_visitor_genus/summary.json')
z=pd.DataFrame(r['drop']).T
assert len(z)==52 and z.gain.min()>0 and z.gain.idxmin()=='Bombus' and z.gain.idxmax()=='Apis'
assert np.allclose([r['full']['gain'],r['full']['expected'],z.loc['Bombus','gain'],z.loc['Bombus','matched_full']],[.136224,.127285,.075446,.081093],atol=1e-6)
assert z.loc['Bombus','n']==13530
z['delta']=z.gain-r['full']['gain']
z['support_change']=z.matched_full-r['full']['gain']
z['within_change']=z.gain-z.matched_full
z.sort_values('gain').to_csv('deletions.csv',index_label='excluded')
print('Verified 18 survey summaries and 52 genus deletions')
p=Path('docs/manuscript_v0_22_submission_20261208')
mapping=read(p/'AUTHOR_ONLY_EVIDENCE_MAP.json')
figmap=read(p/'FIGURE_MAP.json')
assert len(figmap)==15
rename={'Figure_1':'Figure_M4','Figure_2':'Figure_M5','Figure_3':'Figure_M6','Figure_4':'Figure_R9'}
pr_map={v["value"]:k for k,v in mapping["neutral_evidence_mapping"].items() if v["kind"]=="Analysis"}
for name,path in figmap.items():
 svg=(root/path).read_text()
 svg=re.sub(r"<metadata\b[^>]*>.*?</metadata>", "",svg,flags=re.S|re.I)
 if name == "Figure_4":
     # Remove only redundant editorial identifiers in the narrow panel headings.
     for label in ("Local selection", "Geographic masking", "Conditional remote transfer"):
         svg,n=re.subn(re.escape(label)+r" \(PR\d+\)",label,svg)
         assert n==1
 for old,new in pr_map.items():svg=re.sub(r"\b"+re.escape(old)+r"\b",new,svg)
 for k in range(1,6):
     if name==f"Figure_R{k+3}":
         svg=re.sub(r"\b(?:Figure )?S"+str(k)+r"(?=\s*\|)",f"Figure R{k+3}",svg)
 # The archived numerical text and geometry are not regenerated.
 assert not BAD.search(svg)
 temp=Path('work',name+'.svg')
 temp.write_text(svg)
 pdf=Path('supplement',rename.get(name,name)+'.pdf')
 subprocess.run(['inkscape',str(temp),'--export-type=pdf','--export-filename='+str(pdf)],check=True)
 with fitz.open(pdf) as doc:
  assert len(doc)==1 and not BAD.search(doc[0].get_text())
print("Restored 15 supplementary figures")
