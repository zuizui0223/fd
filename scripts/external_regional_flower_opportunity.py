#!/usr/bin/env python3
"""Independent floral survey opportunity: dated source intake and support census only."""
import argparse, collections, itertools, json, math, re
from pathlib import Path
from urllib.error import HTTPError, URLError
import numpy as np
import pandas as pd
from external_measured_resource_network_intake import acquire,csv_table,inventory,binomial
from external_available_resource_use_intake import column_audit,crosswalk

SPECS={
 "maurer":{"doi":"10.5061/dryad.1zcrjdg0b","published_version_date":"2024-04-23",
           "files":["FlowerData.csv","InteractionData.csv","LandscapeData.csv","README.md"]},
 "guezen":{"doi":"10.5061/dryad.zs7h44j7m","published_version_date":"2021-10-08",
           "files":["Bee_visits.csv","Floral_counts.csv","Full_dataset.csv","ReadMe_for_CSV_files.csv"]}}
MKEY=["Country","Site","Sampling.Round"]
FC="Flower.species";FA="Flower.abundance.cm2"
VP="Best.visited.flower.species";VB="Best.insect.ID";VC="insect.abundance"

def literal(v):
    if pd.isna(v):return None
    s=str(v).strip()
    return s or None

def positive_num(s,integer=False):
    z=pd.to_numeric(s,errors="coerce")
    ok=np.isfinite(z)&(z>=0)
    if integer:ok &= z.eq(z.round())
    return z,ok

def maurer(tables):
    f=tables["FlowerData.csv"].copy();v=tables["InteractionData.csv"].copy();l=tables["LandscapeData.csv"].copy()
    req=[(f,MKEY+[FC,FA]),(v,MKEY+[VP,VB,VC]),(l,["Country","Site"])]
    missing=[sorted(set(cols)-set(t.columns)) for t,cols in req]
    if any(missing):return {"status":"documented_headers_unresolved","missing":missing}
    for t,cols in [(f,MKEY),(v,MKEY),(l,["Country","Site"])]:
        for c in cols:t[c]=t[c].map(literal)
    f["plant"]=f[FC].map(binomial);v["plant"]=v[VP].map(binomial);v["visitor"]=v[VB].map(binomial)
    f["area"],fv=positive_num(f[FA]);v["visits"],vv=positive_num(v[VC],True)
    lkeys=set(map(tuple,l[["Country","Site"]].dropna().to_numpy()))
    fvkey=f[MKEY].notna().all(axis=1);vvkey=v[MKEY].notna().all(axis=1)
    fp=f.loc[fv&fvkey&f.plant.notna()&f.area.gt(0)].copy()
    vp=v.loc[vv&vvkey&v.plant.notna()&v.visitor.notna()&v.visits.gt(0)].copy()
    all_fkeys=set(map(tuple,f.loc[fvkey,MKEY].to_numpy()));all_vkeys=set(map(tuple,v.loc[vvkey,MKEY].to_numpy()))
    fkeys=set(map(tuple,fp[MKEY].to_numpy()));vkeys=set(map(tuple,vp[MKEY].to_numpy()))
    # No taxon imputation. Strict literal-binomial keys are a proposed
    # analysis subset, not a complete census of author taxonomic labels.
    def collision(t,source,canon):
        q=t.dropna(subset=[canon])
        return int((q.groupby(canon)[source].nunique()>1).sum())
    out={"status":"support_only",
      "landscape_keys":len(lkeys),"landscapes_per_country":dict(collections.Counter(x[0] for x in lkeys)),
      "landscape_duplicate_rows":int(l.duplicated(["Country","Site"],keep=False).sum()),
      "all_flower_site_rounds":len(all_fkeys),"all_visit_site_rounds":len(all_vkeys),
      "flower_round_labels":sorted({x[2] for x in all_fkeys}),
      "visit_round_labels":sorted({x[2] for x in all_vkeys}),
      "flower_site_rounds_not_in_landscape":sum(x[:2] not in lkeys for x in all_fkeys),
      "visit_site_rounds_not_in_landscape":sum(x[:2] not in lkeys for x in all_vkeys),
      "literal_survey_context_overlap":len(all_fkeys&all_vkeys),
      "flower_rows":len(f),"flower_valid_nonnegative_numeric":int(fv.sum()),
      "flower_positive_binomial_rows":len(fp),"flower_binomial_labels":int(fp.plant.nunique()),
      "flower_source_name_collisions":collision(f,FC,"plant"),
      "flower_duplicate_full_rows":int(f.duplicated(keep=False).sum()),
      "flower_duplicate_context_taxon_rows":int(fp.duplicated(MKEY+["plant"],keep=False).sum()),
      "interaction_rows":len(v),"visit_valid_nonnegative_integer_rows":int(vv.sum()),
      "all_valid_positive_visit_count":int(v.loc[vv&v.visits.gt(0),"visits"].sum()),
      "positive_binomial_visit_rows":len(vp),"positive_binomial_visit_count":int(vp.visits.sum()),
      "visited_binomial_plants":int(vp.plant.nunique()),"visitor_binomials":int(vp.visitor.nunique()),
      "visit_plant_name_collisions":collision(v,VP,"plant"),"visitor_name_collisions":collision(v,VB,"visitor"),
      "visit_duplicate_full_rows":int(v.duplicated(keep=False).sum()),
      "visit_duplicate_context_pair_rows":int(vp.duplicated(MKEY+["plant","visitor"],keep=False).sum()),
      "positive_binomial_context_overlap":len(fkeys&vkeys)}
    floral={tuple(k):set(g.plant) for k,g in fp.groupby(MKEY)}
    merged=vp.merge(fp[MKEY+["plant"]].drop_duplicates(),on=MKEY+["plant"],how="inner",validate="many_to_one")
    out["matched_positive_survey_visit_count"]=int(merged.visits.sum())
    out["matched_visit_fraction_of_binomial"]=float(merged.visits.sum()/vp.visits.sum()) if vp.visits.sum()>0 else None
    out["matched_plant_labels"]=int(merged.plant.nunique())
    out["matched_visitor_labels"]=int(merged.visitor.nunique())
    out["matched_landscapes"]=len(merged[["Country","Site"]].drop_duplicates())
    # Counts only: proposed same-season cross-country support for later
    # prediction conditional on independently observed plant identities.
    # All insects are bees OR hoverflies, no guessed family assignment.
    # Bombus exact genus is a separate unambiguous bee subset.
    def census(x):
        counts={tuple(k):int(g.visits.sum()) for k,g in x.groupby(MKEY+["visitor"])}
        by=collections.defaultdict(list)
        for (c,s,r,b),n in counts.items():
            if n>=5:by[(r,b)].append((c,s,r))
        out=[]
        for (r,b),keys in sorted(by.items()):
            for k in keys:
                other=[t for t in keys if t[0]!=k[0]]
                if len({t[:2] for t in other})<2:continue
                u=floral[k]&set().union(*(floral[t] for t in other))
                if len(u)<3:continue
                out.append((k,b,len(u)))
        return {"candidate_test_context_species_rows":len(counts),
                "eligible_ge5_visit_rows":sum(n>=5 for n in counts.values()),
                "provisional_cross_country_targets":len(out),
                "target_countries":sorted({k[0] for k,b,n in out}),
                "target_landscapes":len({k[:2] for k,b,n in out}),
                "target_visitor_species":len({b for k,b,n in out}),
                "shared_survey_plant_count_range":[min(n for k,b,n in out),max(n for k,b,n in out)] if out else None,
                "targets_by_country":dict(collections.Counter(k[0] for k,b,n in out))}
    out["all_binomial_visitors_support"]=census(merged)
    out["bombus_only_support"]=census(merged.loc[merged.visitor.str.startswith("bombus ")])
    return out

def guezen(tables):
    # No guessed plot, time, taxon or reward column. Preserve original
    # header and codebook descriptions, then require manual review.
    d=tables["ReadMe_for_CSV_files.csv"]
    code=[]
    pattern=re.compile(r"flower|plant|bee|visit|site|transect|quadrat|period|date|count|species|genus|habitat|volume|round",re.I)
    for row in d.itertuples(index=False,name=None):
        s=" | ".join(str(x) for x in row if not pd.isna(x))
        if pattern.search(s) and len(s)<=450 and not re.search(r"@|https?://",s):
            code.append(s)
    return {"status":"codebook_and_literal_key_audit_only","codebook_definition_rows":code[:100],
            "candidate_literal_overlaps":crosswalk({k:v for k,v in tables.items() if k!="ReadMe_for_CSV_files.csv"})}

def self_test():
    f=pd.DataFrame([["CH","1","1","Trifolium repens",1],["FR","2","1","Trifolium repens",2]],
                   columns=MKEY+[FC,FA])
    v=pd.DataFrame([["CH","1","1","Trifolium repens","Bombus terrestris",5],
                    ["FR","2","1","Lotus corniculatus","Bombus terrestris",7]],
                   columns=MKEY+[VP,VB,VC])
    l=pd.DataFrame([["CH","1"],["FR","2"]],columns=["Country","Site"])
    x=maurer({"FlowerData.csv":f,"InteractionData.csv":v,"LandscapeData.csv":l})
    assert x["matched_positive_survey_visit_count"]==5 and x["positive_binomial_visit_count"]==12
    assert x["all_binomial_visitors_support"]["provisional_cross_country_targets"]==0
    print("FD_REGIONAL_FLOWER_OPPORTUNITY_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=list(SPECS));p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    out={"source":a.source,"requested":SPECS[a.source],
         "scope":"Publisher-digest-verified source/schema and observed independent-flower/visit support only. No ecological effect, predictive fit, absence inference or independent-replication claim."}
    try:
        members,pins=acquire(SPECS[a.source]);out["pins"]=pins
        tables={n:csv_table(b) for n,b in members.items() if n.endswith(".csv")}
        out["tables"]={n:column_audit(t) for n,t in tables.items()}
        out["audit"]=maurer(tables) if a.source=="maurer" else guezen(tables)
    except HTTPError as e:out["audit"]={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:out["audit"]={"status":"transport_error","error_type":type(e).__name__}
    except Exception as e:out["audit"]={"status":"schema_or_integrity_unresolved","error_type":type(e).__name__,"detail":str(e)[:300]}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_REGIONAL_FLOWER_OPPORTUNITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
