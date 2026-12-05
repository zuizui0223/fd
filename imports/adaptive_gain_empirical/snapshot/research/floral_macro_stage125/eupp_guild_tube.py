"""Original EuPPollNet multi-guild within-network tube-rank screen."""
import argparse,hashlib,json,re,zipfile
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import rankdata
SPECS={14313209081:("efa944763aa5971f7642f063295436119c9cafae204325922e9979f3214d1d85","combined/original_NHM_text_traits_compact.csv"),14316616619:("fd4b12ac1074833d08b2569004bd458dc212a5303ba635376a45d16ea9b2eec7","original_plant_network_year_observed_guilds_text_spectra.csv")}
def read(root,id):
    sha,m=SPECS[id];p=root/f"github-actions-artifact-{id}.zip"
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError("source digest drift")
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(m),low_memory=False)
def num(v):
    m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(v),re.I)
    return float(m[1]) if m and 0<float(m[1])<150 else np.nan
def run(root):
    e=read(root,14316616619);t=read(root,14313209081)
    if len(e)!=18798 or len(t)!=59369:raise ValueError("source count drift")
    t["sp"]=t.taxon.str.casefold().str.strip();e["sp"]=e.Original_plant_accepted_name_literal.str.casefold().str.strip()
    if t.sp.duplicated().any():raise ValueError("duplicate source plant")
    for k in ["min","max"]:t[k]=t[f"corolla tube {k}. length [cm]"].map(num)
    t["tube"]=t["max"].where(t["min"].notna()&(t["min"]<=t["max"]))
    t["genus"]=t.sp.str.split().str[0]
    x=e.merge(t[["sp","tube","genus"]],on="sp",validate="m:1");x=x[x.tube.notna()].copy()
    if len(x)!=8161 or x.sp.nunique()!=300:raise ValueError("tube coverage drift")
    x["publication"]=x.Author_study_DOI.where(x.Author_study_DOI.notna()&x.Author_study_DOI.ne("Unpublished"),x.Study_id)
    x["bee"]=x.n_observed_Bombus+x.n_observed_other_bee
    contrasts={"Bombus_vs_other_bees":("n_observed_Bombus","n_observed_other_bee",r"bees|hymenoptera"),"bees_vs_diptera":("bee","n_observed_diptera",r"diptera|syrphid|tachinid|conopid|bombylid"),"lepidoptera_vs_bees":("n_observed_lepidoptera","bee",r"lepidoptera|lpidoptera|butterfl"),"coleoptera_vs_bees":("n_observed_coleoptera","bee",r"coleoptera")}
    results={}
    for name,(a,b,sc) in contrasts.items():
        q=x[x.Author_study_taxa_recorded.str.contains(sc,case=False,regex=True,na=False)&~x.Author_study_taxa_recorded.eq("Bumblebees")]
        rec=[]
        for keys,g in q.groupby(["Study_id","Network_id","Year_from_original_date"]):
            if len(g)<5 or g.sp.nunique()<5 or g.tube.nunique()<3:continue
            if g[a].sum()<5 or g[b].sum()<5:continue
            rr=(rankdata(g.tube)-1)/(len(g)-1);w=g[a].to_numpy();v=g[b].to_numpy()
            delta=float(np.average(rr,weights=w)-np.average(rr,weights=v))
            inc=float(np.average(rr,weights=w>0)-np.average(rr,weights=v>0))
            gr=[]
            for _,h in g.groupby("genus"):
                if len(h)<2 or h.tube.nunique()<2 or h[a].sum()<1 or h[b].sum()<1:continue
                r=(rankdata(h.tube)-1)/(len(h)-1)
                gr.append(float(np.average(r,weights=h[a])-np.average(r,weights=h[b])))
            rec.append({"publication":g.publication.iloc[0],"study":keys[0],"delta":delta,"inc":inc,"within_genus":np.mean(gr) if gr else np.nan,"species":g.sp.nunique()})
        d=pd.DataFrame(rec)
        if not len(d):continue
        s=d.groupby("publication")[["delta","inc","within_genus"]].mean();r={}
        for key in s:
            v=s[key].dropna().to_numpy();rng=np.random.default_rng(20261129)
            boot=v[rng.integers(0,len(v),(1999,len(v)))].mean(axis=1) if len(v) else []
            r[key]={"n_source_groups":len(v),"mean":float(np.mean(v)) if len(v) else None,"positive":int((v>0).sum()),"range95":np.quantile(boot,[.025,.975]).tolist() if len(v) else None}
        results[name]={"networks":len(d),"studies":int(d.study.nunique()),"source_groups":len(s),"mean_species_per_network":float(d.species.mean()),"results":r}
    return {"source_unique_tube_plants":300,"source_plant_network_rows":8161,"results":results,"literal_DOI_grouping_not_independent_publication_validation":True,"no_effort_standardized_abundance_or_preference":True,"missing_trait_not_zero":True}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    d=run(a.archives);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(d,indent=2,sort_keys=True)+"\n");print("STAGE125_EUPP_MACRO_PILOT",json.dumps(d,sort_keys=True))
