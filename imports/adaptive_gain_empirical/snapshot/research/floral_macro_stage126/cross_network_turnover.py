#!/usr/bin/env python3
"""Cross-network recorded guild trait alignment under plant identity turnover.
EuPP v1.3.0 × NHM × original network coordinates. Not availability/preference,
species-specific receiver conservation, standardized effort, or causal effect.
"""
import argparse,hashlib,itertools,json,re,zipfile
from pathlib import Path
import pandas as pd,numpy as np
SPECS={
14316616619:("fd4b12ac1074833d08b2569004bd458dc212a5303ba635376a45d16ea9b2eec7","original_plant_network_year_observed_guilds_text_spectra.csv"),
14313209081:("efa944763aa5971f7642f063295436119c9cafae204325922e9979f3214d1d85","combined/original_NHM_text_traits_compact.csv"),
14383900449:("63c877a6993fd6afb2ce6566482fa9661307cb01d361002b7596cb97d4d28439","original_1864_network_sites_worldclim_wind_climate_normals.csv")}
HUES={"white":"white|whitish|cream|ivory","yellow":"yellow|yellowish|golden","purple":"purple|purplish|violet|violaceous|lilac|lavender|mauve","blue":"blue|bluish|azure|cyan","pink":"pink|pinkish|rose|rosy|salmon","red":"red|reddish|scarlet|crimson|maroon|carmine","orange":"orange|orangish|copper","green":"green|greenish","brown":"brown|brownish","black":"black|blackish","gray":"grey|gray|greyish|grayish"}
def read(root,id):
    sha,m=SPECS[id];p=root/f"github-actions-artifact-{id}.zip"
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError("original archive SHA drift")
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(m),low_memory=False)
def num(v):
    m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(v),re.I)
    return float(m[1]) if m and 0<float(m[1])<150 else np.nan
def hue(row):
    v=" ".join(str(row[k]) for k in ("flower colour","petal colour","corolla colour")).lower()
    h=[k for k,p in HUES.items() if re.search(r"(?<![a-z])(?:"+p+r")(?![a-z])",v)]
    return h[0] if len(h)==1 else None
def prepare(root):
    e=read(root,14316616619);t=read(root,14313209081);geo=read(root,14383900449)
    if (len(e),len(t),len(geo))!=(18798,59369,1864):raise ValueError("original source counts changed")
    for k in ["min","max"]:t[k]=t[f"corolla tube {k}. length [cm]"].map(num)
    t=t[t["min"].notna()&t["max"].notna()&t["min"].le(t["max"])].copy()
    t["sp"]=t.taxon.str.casefold().str.strip();t["genus"]=t.sp.str.split().str[0]
    if t.sp.duplicated().any():raise ValueError("duplicate source name")
    cuts=np.unique(np.quantile(t["max"],[.25,.5,.75]));t["bin"]=np.digitize(t["max"],cuts);t["hue"]=t.apply(hue,axis=1)
    e["sp"]=e.Original_plant_accepted_name_literal.str.casefold().str.strip()
    e["publication"]=e.Author_study_DOI.where(e.Author_study_DOI.notna()&e.Author_study_DOI.ne("Unpublished"),e.Study_id)
    e=e[e.Author_study_taxa_recorded.str.contains("bees|hymenoptera",case=False,regex=True,na=False)&~e.Author_study_taxa_recorded.eq("Bumblebees")]
    g=geo[geo.source_network_original_distinct_coordinate_count.eq(1)][["Study_id","Network_id","Year","Latitude_original","Longitude_original"]].dropna().rename(columns={"Year":"Year_from_original_date"})
    e=e.merge(g,on=["Study_id","Network_id","Year_from_original_date"],validate="m:1")
    q=e.merge(t[["sp","genus","bin","hue"]],on="sp",validate="m:1")
    receipt={"tube_bins_cm":cuts.tolist(),"original_tube_source_plants":len(t),"joined_tube_plants":int(q.sp.nunique()),"joined_single_hue_and_tube_plants":int(q[q.hue.notna()].sp.nunique())}
    if (receipt["original_tube_source_plants"],receipt["joined_tube_plants"],receipt["joined_single_hue_and_tube_plants"])!=(11252,289,47):raise ValueError("source pilot cohort changed")
    return q,receipt
def geo_dist(a,b):
    r=np.pi/180;lat1=a["lat"]*r;lat2=b["lat"]*r;lon=(a["lon"]-b["lon"])*r
    return 6371*2*np.arcsin(np.sqrt(np.clip(np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(lon/2)**2,0,1)))
def genera(s):return {p.split()[0] for p in s}
def hosts_supported(s):return len(s)>=5 and len(genera(s))>=3
def exclusive_pools(a,b,genus_disjoint):
    p=a-b;v=b-a
    if genus_disjoint:
        common=genera(a)&genera(b)
        p={i for i in p if i.split()[0] not in common};v={i for i in v if i.split()[0] not in common}
    if p&v or (genus_disjoint and genera(p)&genera(v)):raise ValueError("identity overlap not excluded")
    return p,v
def profile(h,p,host,k):
    z=host&p
    if not hosts_supported(z):return None
    return np.bincount([h["states"][i] for i in z],minlength=k)/len(z)-np.bincount([h["states"][i] for i in p],minlength=k)/len(p)
def networks(q,panel):
    a=(q if panel=="tube" else q[q.hue.notna()]).copy()
    a["state"]=a["bin"] if panel=="tube" else list(zip(a["bin"],a["hue"]))
    st={s:i for i,s in enumerate(sorted(set(a.state)))};k=len(st);a["s"]=a.state.map(st)
    nets=[]
    for key,h in a.groupby(["Study_id","Network_id","Year_from_original_date"]):
        h=h[(h.n_observed_Bombus+h.n_observed_other_bee)>0].copy()
        pool=set(h.sp);ha=set(h[h.n_observed_Bombus>0].sp);hb=set(h[h.n_observed_other_bee>0].sp)
        if len(pool)<10 or not hosts_supported(ha) or not hosts_supported(hb):continue
        nets.append(dict(key=key,source=h.publication.iloc[0],lat=h.Latitude_original.iloc[0],lon=h.Longitude_original.iloc[0],pool=pool,ha=ha,hb=hb,states=dict(zip(h.sp,h.s))))
    return nets,k
def cross(nets,k,min_km,genus_disjoint):
    out=[]
    for h,j in itertools.combinations(nets,2):
        if h["source"]==j["source"] or geo_dist(h,j)<min_km:continue
        p,v=exclusive_pools(h["pool"],j["pool"],genus_disjoint)
        if min(len(p),len(v))<10:continue
        A=profile(h,p,h["ha"],k);B=profile(h,p,h["hb"],k);C=profile(j,v,j["ha"],k);D=profile(j,v,j["hb"],k)
        if any(x is None for x in (A,B,C,D)):continue
        same=(A@C+B@D)/2;different=(A@D+B@C)/2
        out.append((h["source"],j["source"],h["key"],j["key"],same,different,same-different))
    if not out:return {"status":"insufficient_support","network_pairs":0}
    d=pd.DataFrame(out,columns=["s1","s2","n1","n2","same","different","delta"])
    d["sourcepair"]=[tuple(sorted((a,b))) for a,b in zip(d.s1,d.s2)]
    sp=d.groupby("sourcepair").delta.mean();src=set(d.s1)|set(d.s2)
    l=[d[(d.s1!=s)&(d.s2!=s)].groupby("sourcepair").delta.mean().mean() for s in src]
    l=[x for x in l if np.isfinite(x)]
    return {"status":"estimated_descriptive" if len(sp)>=10 and len(src)>=5 else "small_support_descriptive_only",
            "network_pairs":len(d),"unique_networks":len(set(d.n1)|set(d.n2)),"source_pairs":len(sp),"sources":len(src),
            "equal_source_pair_mean_delta":float(sp.mean()),"positive_source_pairs":int((sp>0).sum()),
            "leave_one_source_out_minmax":[float(min(l)),float(max(l))] if l else None}
def run(root):
    q,receipt=prepare(root);results={}
    for panel in ["tube","tube_hue"]:
        nets,k=networks(q,panel)
        results[panel]={"eligible_networks":len(nets),"eligible_sources":len({h["source"] for h in nets}),"contrasts":{}}
        for km in [500,1000]:
            for gd in [False,True]:
                results[panel]["contrasts"][f"{km}_{'genus' if gd else 'species'}_disjoint"]=cross(nets,k,km,gd)
    return {"source_receipt":receipt,"results":results,"source_pairs_and_networks_reused_not_independent":True,"reference_pool_recorded_bee_hosts_not_available_flora":True,"no_causal_preference_learning_or_same_receiver_species_claim":True}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    d=run(a.archives);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+"\n");print("STAGE126_CROSS_NETWORK_GUILD_TURNOVER",json.dumps(d,sort_keys=True,allow_nan=False))
