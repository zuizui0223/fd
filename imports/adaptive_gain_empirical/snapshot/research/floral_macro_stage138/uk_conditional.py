#!/usr/bin/env python3
"""Conditional representation of class proportions among concurrent censused plants.
A separate community-level descriptive question after strict bee/genus test failed.
No substitution of repeat-only dates, or assertion that census is complete.
"""
import argparse,collections,json,sys
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage137"))
from field_semantics import pinned,table,harmonize_event,canon_names,load_parent,exact_family_map,FAMILIES,MISSING,EVENT,PANELS,eventset
def run(archive,outdir):
    e,t,_=load_parent(archive);m,pin=pinned("heathland")
    v,_=table(m[next(k for k in m if "network_data.csv" in k)],["site_name","plot","period","date","survey_repeat","plant_sp","insect_sp","insect_order","insect_family","freq_observed"])
    c,_=table(m[next(k for k in m if "phenology_data.csv" in k)],["site_name","plot","period","date","survey_repeat","species","freq"])
    v,ok=harmonize_event(v);c,ck=harmonize_event(c)
    v["plant"],_=canon_names(v,"plant_sp");v["bee"],_=canon_names(v,"insect_sp");c["plant"],_=canon_names(c,"species")
    v["family"]=v.insect_family.str.strip().str.casefold()
    v["nvis"]=pd.to_numeric(v.freq_observed,errors="coerce");c["freq"]=pd.to_numeric(c.freq,errors="coerce")
    v=v[ok&v.period.eq("before")&v.plant.notna()&v.bee.notna()&v.insect_order.str.strip().str.casefold().eq("hymenoptera")&v.nvis.gt(0)&np.isfinite(v.nvis)].copy()
    fm=exact_family_map(e)
    b=v.bee.map(fm)
    v=v[v.family.isin(MISSING)&b.notna()].copy()
    c=c[ck&c.period.eq("before")&c.plant.notna()&c.freq.gt(0)&np.isfinite(c.freq)].copy()
    cv=set(c[EVENT+["plant"]].itertuples(index=False,name=None))
    vk=set(v[EVENT+["plant"]].itertuples(index=False,name=None))
    assert len(v)==322 and v.bee.nunique()==13 and v.plant.nunique()==24
    assert len(vk)==151 and len(vk&cv)==56 and len(eventset(v)&eventset(c))==77
    results={}
    for label in PANELS:
        t0=t[t.panel.eq(label)]
        st=dict(zip(t0.plant,t0.state_label));fam=dict(zip(t0.plant,t0.family))
        q=v[v.plant.isin(st)];r=c[c.plant.isin(st)]
        pools={k:g.groupby("plant").freq.sum().to_dict() for k,g in r.groupby(EVENT)}
        attr=collections.Counter();rows=[]
        for k,g in q.groupby(EVENT):
            attr["recorded_trait_covered_events"]+=1
            a=pools.get(k,{})
            if len(a)<2:continue
            attr["at_least_two_census_plant_species"]+=1
            h=g.groupby("plant").nvis.sum().to_dict()
            matched=set(h)&set(a)
            if not matched:continue
            attr["positive_matching_visits"]+=1
            if len({st[p] for p in a})<2:continue
            attr["multiple_census_trait_states"]+=1
            total=sum(h.values());use=sum(h[p] for p in matched)
            O=collections.Counter();E=collections.Counter();F=collections.Counter()
            for p in matched:O[st[p]]+=h[p]/use;F[fam[p]]+=h[p]/use
            for p,w in a.items():E[st[p]]+=w/sum(a.values())
            by=collections.defaultdict(dict)
            for p,w in a.items():by[fam[p]][p]=w
            G=collections.Counter()
            for f,w in F.items():
                den=sum(by[f].values())
                for p,n in by[f].items():G[st[p]]+=w*n/den
            labs=sorted(set(st.values()))
            o=np.array([O[s] for s in labs]);b=np.array([E[s] for s in labs]);c0=np.array([G[s] for s in labs])
            assert np.isclose(o.sum(),1) and np.isclose(b.sum(),1) and np.isclose(c0.sum(),1)
            row={"site":k[0],"retained_visit_mass":use/total,
                 "TV_observed_census":float(abs(o-b).sum()/2),"TV_observed_family_matched":float(abs(o-c0).sum()/2)}
            row.update({"total_"+s:float(x) for s,x in zip(labs,o-b)})
            row.update({"family_"+s:float(x) for s,x in zip(labs,c0-b)})
            row.update({"residual_"+s:float(x) for s,x in zip(labs,o-c0)})
            rows.append(row)
        d=pd.DataFrame(rows);out={"attrition":dict(attr),"events":len(d),"sites":0,"status":"insufficient_support"}
        if len(d):
            g=d.groupby("site").mean()
            out.update(sites=len(g),status="descriptive_single_study" if len(g)>=10 and len(d)>=30 else "insufficient_support_descriptive",
                       equal_site_means={k:float(v) for k,v in g.mean().items()})
        results[label]=out
        print("STAGE138_UK_CONDITIONAL",label,json.dumps(out,allow_nan=False),flush=True)
    outdir.mkdir(parents=True,exist_ok=True)
    (outdir/"stage138_uk_conditional.json").write_text(json.dumps({"source":pin,"results":results,
          "conditioning_on_census_matched_recorded_visits":True,"unmatched_visits_not_imputed":True,
          "not_independent_source_or_actual_choice":True},indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--outdir",type=Path,required=True)
    a=p.parse_args();run(a.archive,a.outdir)
