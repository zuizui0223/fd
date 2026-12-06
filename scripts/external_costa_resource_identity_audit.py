#!/usr/bin/env python3
"""Bounded Costa Rica identity/census audit, not an empirical niche estimator."""
import argparse,collections,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from external_measured_resource_temporal_alignment import pinned,DIR
from external_measured_resource_network_intake import csv_table,binomial

EPS=1e-10
def literal(v):
    return None if pd.isna(v) or not str(v).strip() else str(v).strip()
def fold(v):
    x=literal(v)
    return None if x is None else " ".join(x.casefold().split())
def shape(v):
    x=literal(v)
    if x is None:return "missing"
    return re.sub(r"\d+","0",re.sub(r"[a-z]+","a",re.sub(r"[A-Z]+","A",x)))
def exact(v):return binomial(v)
def underscore(v):
    x=literal(v)
    return None if x is None else binomial(x.replace("_"," "))
def separators(v):
    x=literal(v)
    return None if x is None else binomial(re.sub(r"[_.]+"," ",x))
RULES={"literal":literal,"case_whitespace":fold,"exact_binomial":exact,
       "underscore_binomial":underscore,"underscore_dot_binomial":separators}
def profile(series):
    xs=[literal(v) for v in series];unique={x for x in xs if x is not None}
    return {"rows":len(xs),"nonempty":sum(x is not None for x in xs),
            "literal_unique":len(unique),
            "unique_label_shapes":dict(collections.Counter(shape(x) for x in sorted(unique))),
            "rule_counts":{k:{"accepted_rows":sum(fn(x) is not None for x in xs),
                             "unique_keys":len({fn(x) for x in unique if fn(x) is not None})}
                           for k,fn in RULES.items()}}
def map_keys(series,fn):
    d=collections.defaultdict(set)
    for v in series:
        a=literal(v);b=fn(v)
        if a is not None and b is not None:d[b].add(a)
    return d
def correspondence(a,b,fn):
    am,bm=map_keys(a,fn),map_keys(b,fn)
    ca={k for k,v in am.items() if len(v)>1};cb={k for k,v in bm.items() if len(v)>1}
    shared=set(am)&set(bm);unique=shared-ca-cb
    return {"plant_table_keys":len(am),"interaction_keys":len(bm),
            "shared_keys":len(shared),"unambiguous_shared_keys":len(unique),
            "plant_colliding_keys":len(ca),"interaction_colliding_keys":len(cb),
            "interaction_unmatched_keys":len(set(bm)-set(am)),
            "plant_unmatched_keys":len(set(am)-set(bm))}
def genus_audit(s,g,fn):
    rows=0;ok=0;keys=set();conflicts=set()
    for a,b in zip(s,g):
        x=fn(a);y=fold(b)
        if x is None or y is None:continue
        rows+=1;keys.add(x)
        if x.split()[0]==y:ok+=1
        else:conflicts.add(x)
    return {"comparable_rows":rows,"agree_rows":ok,"distinct_keys":len(keys),"conflicting_keys":len(conflicts)}
def audit(p,q):
    assert len(p)==58 and len(q)==213
    assert {"species","Volumen","Concent","Fl_length","Fl_opening"}<=set(p)
    assert {"Site","Genus","plant_revised_name","Genus_h","hummingbird","NoInterac","Sampling.hours","Volumen","Concent"}<=set(q)
    c=pd.to_numeric(q.NoInterac,errors="coerce").to_numpy(float)
    h=pd.to_numeric(q["Sampling.hours"],errors="coerce").to_numpy(float)
    assert np.isfinite(c).all() and (c>0).all() and (c==np.floor(c)).all()
    ps=q.plant_revised_name.map(literal);bs=q.hummingbird.map(literal);ss=q.Site.map(literal)
    complete=ps.notna()&bs.notna()&ss.notna()
    k=pd.DataFrame({"plant":ps,"bird":bs,"site":ss})
    out={"raw_census":{"interaction_rows":len(q),"positive_integer_visits_all_rows":int(c.sum()),
          "complete_literal_identity_rows":int(complete.sum()),"visits_complete_literal_identities":int(c[complete].sum()),
          "literal_plants":int(ps.nunique()),"literal_birds":int(bs.nunique()),"literal_sites":int(ss.nunique()),
          "duplicate_literal_key_rows":int(k.loc[complete].duplicated(keep=False).sum()),
          "positive_finite_effort_rows":int((np.isfinite(h)&(h>0)).sum())},
        "identity_profiles":{"plant_table":profile(p.species),"interaction_plant":profile(q.plant_revised_name),
                             "interaction_bird":profile(q.hummingbird),"plant_genus":profile(q.Genus),
                             "bird_genus":profile(q.Genus_h),"site":profile(q.Site)},
        "formatting_only_diagnostics":{}}
    for label,fn in RULES.items():
        z={"plant_crosswalk":correspondence(p.species,q.plant_revised_name,fn)}
        if label.endswith("binomial"):
            z["plant_genus_agreement"]=genus_audit(q.plant_revised_name,q.Genus,fn)
            z["bird_genus_agreement"]=genus_audit(q.hummingbird,q.Genus_h,fn)
        pm,bm=map_keys(p.species,fn),map_keys(q.plant_revised_name,fn)
        allowed={a for a in set(pm)&set(bm) if len(pm[a])==len(bm[a])==1}
        good=q.plant_revised_name.map(fn).isin(allowed)
        z["unambiguous_plant_matched_rows"]=int(good.sum());z["unambiguous_plant_matched_visits"]=int(c[good].sum())
        out["formatting_only_diagnostics"][label]=z
    # Reproduce published targets separately; do not equate code identities
    # with species, sum over unmatched codes, or choose a best matching rule.
    out["original_target"]={"plants":59,"birds":22,"sites":10,"visits":6925}
    out["raw_count_matches_target"]={k:out["raw_census"][f"literal_{k}"]==v for k,v in out["original_target"].items() if k!="visits"}
    out["raw_count_matches_target"]["visits"]=int(c.sum())==6925
    return out
def readme_fields(raw):
    # Extract only lines explicitly defining the columns/labels and units;
    # avoid contact details or entire copyrighted README reproduction.
    t=raw.decode("utf-8-sig",errors="strict")
    terms=re.compile(r"plant_revised_name|hummingbird|Genus_h|NoInterac|Sampling[.]hours|Volumen|Concent|Fl_length|Fl_opening|species code|abbreviat|identif|data file",re.I)
    a=[l.strip()[:400] for l in t.splitlines() if terms.search(l) and not re.search(r"@|https?://",l)]
    return {"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"documented_column_definition_lines":a[:40]}
def self_test():
    a=pd.Series(["Rosa canina","Rosa alba"])
    b=pd.Series(["Rosa_canina","Rosa_alba","Rosa_alba"])
    assert correspondence(a,b,underscore)["shared_keys"]==2
    assert correspondence(a,b,exact)["shared_keys"]==0
    assert correspondence(a,pd.Series(["Rosa_alba","Rosa.alba"]),separators)["interaction_colliding_keys"]==1
    assert genus_audit(b,pd.Series(["Rosa"]*3),underscore)["agree_rows"]==3
    print("FD_COSTA_IDENTITY_AUDIT_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    members,pins=pinned("costa_rica")
    old=json.loads((DIR/"measured_resource_costa_rica_temporal_verified_job_log.json").read_text())["result"]
    assert pins["selected_members"]==old["pins"]["selected_members"]
    x=csv_table(members["1_Plant_level.csv"]);y=csv_table(members["2_Interactions_level.csv"])
    assert list(x)==old["audit"]["plant_schema"]["headers"] and list(y)==old["audit"]["interaction_schema"]["headers"]
    out={"pins":pins,"audit":audit(x,y),"readme":readme_fields(members["README.md"]),
         "status":"identity_diagnostic_only","scope":"No taxonomic crosswalk admitted, no niche score, no original census gate change. Literal counts and fixed formatting-only audit, not proof of species identity."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_COSTA_IDENTITY_AUDIT_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
