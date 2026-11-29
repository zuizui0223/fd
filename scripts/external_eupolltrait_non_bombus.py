#!/usr/bin/env python3
"""Test average size conservation in independently randomized non-Bombus subwebs."""
import argparse
import json
import pathlib
import tempfile
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits, network
from external_eupolltrait_size_tail import compare, panel, self_test as tail_self_test
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download


def is_bombus(name):
    return name.split()[0].casefold() == "bombus"


def filter_traits(tab):
    return {k:v for k,v in tab.items() if not is_bombus(k)}


def detected_keys(d):
    """Recorded Bombus on each focal plant, including trait-unmatched recognized bees."""
    q = d.loc[d.group.eq("bee") & d.name.map(is_bombus),
              ["Study_id","year","Latitude","Longitude",PLANT]].drop_duplicates()
    return {(s,int(y),(lat,lon),p) for s,y,lat,lon,p in q.itertuples(index=False,name=None)}


def neither_detected(rows, keys):
    if rows.empty:
        return rows.copy()
    mask = [(s,int(y),a,p) not in keys and (s,int(y),b,p) not in keys
            for s,y,p,a,b in rows[["study","year","plant","site_a","site_b"]].itertuples(index=False,name=None)]
    return rows.loc[mask].copy()


def self_test():
    tail_self_test()
    assert filter_traits({"bombus terrestris":1.0,"Bombus lapidarius":2.0,"apis mellifera":3.0}) == {"apis mellifera":3.0}
    d = pd.DataFrame({"Study_id":["a","a","a"],"year":[2020]*3,
        "Latitude":[1,1,2],"Longitude":[0]*3,PLANT:["Genus species","Genus other","Genus species"],
        "group":["bee","bee","bee"],"name":["bombus terrestris","bombus terrestris","apis mellifera"]})
    r = pd.DataFrame({"study":["a","a"],"year":[2020]*2,
        "plant":["Genus species","Other species"],"site_a":[(1,0)]*2,"site_b":[(2,0)]*2})
    assert list(neither_detected(r,detected_keys(d)).plant)==["Other species"]
    print("FD_EUPOLLTRAIT_NON_BOMBUS_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=pathlib.Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,meta,pins=load_traits()
    full,selection=corrected_traits(m,"bee")
    tab=filter_traits(full)
    removed={k for k in full if is_bombus(k)}
    assert removed and len(tab)+len(removed)==len(full)
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);npins={}
        for f,(sha,blob) in SOURCES.items():
            npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False)
        assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        keys,audit=scope(md)
        mp,ma=components(md)
        dc={mp[s] for s in audit["discovery_study_ids"]}
        results={}
        for label,elig in (("validation",keys),("discovery",None)):
            d,na=prepare_network(raw,md,eligible_study_year=elig)
            if label=="validation":
                assert not set(d.Study_id)&set(audit["discovery_study_ids"])
            fm=tax.set_index("name").family.to_dict()
            q=d.loc[d.group.eq("bee")&d.name.isin(full)&d.name.map(fm).eq(d.family)]
            assert len(q)==({"validation":438950,"discovery":45164}[label])
            assert q.name.nunique()==({"validation":501,"discovery":484}[label])
            # Removing genus from the trait carrier table rebuilds all subweb
            # nodes, local binary margins, eligible site sets and randomizations.
            rows,diag=network(d,tab,"bee",tax,pair_fn=compare)
            strict=rows.loc[rows.min_exclusive.ge(2)] if not rows.empty else rows.copy()
            natural=neither_detected(rows,detected_keys(d))
            res={"network":diag,"network_name_audit":na,
                "original_trait_linked_bombus_species":int(q.name.isin(removed).groupby(q.name).any().sum()),
                "original_trait_linked_bombus_records":int(q.name.isin(removed).sum()),
                "all_exclusive_sizes":panel(rows,mp),
                "both_exclusive_ge2_descriptive":panel(strict,mp),
                "neither_focal_site_has_bombus_record_descriptive":panel(natural,mp)}
            if label=="validation":
                separate=rows.loc[~rows.study.map(mp).isin(dc)] if not rows.empty else rows.copy()
                res["excluding_discovery_components_descriptive"]=panel(separate,mp)
            results[label]=res
            print("FD_EUPOLLTRAIT_NON_BOMBUS_PANEL",label,json.dumps(res,allow_nan=False),flush=True)
        primary=results["validation"]["all_exclusive_sizes"]["cross"]
        out={"source_pins":pins,"network_source_pins":npins,"selection":selection,
             "scope_audit":audit,"metadata_components":ma,
             "removed_bombus_trait_species":len(removed),"non_bombus_trait_species":len(tab),
             "panels":results,"primary_supported":primary.get("supported",False),
             "scope":"Post-tail-result robustness of established mean cross-distance conservation after removing Bombus from all carrier networks. Rebuild fixed local degrees and overlap conditioning. Cross-distance gain is the only directional primary. Tail asymmetry remains descriptive and cannot rescue the previously failed general-tail test. New support differs; not a paired causal removal effect, true absence, geographic replication, or pollination outcome."}
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(out,indent=2,allow_nan=False))
        print("FD_EUPOLLTRAIT_NON_BOMBUS_RESULT",json.dumps(out,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
