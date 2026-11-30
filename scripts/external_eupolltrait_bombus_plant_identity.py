#!/usr/bin/env python3
"""Test plant-specific conservation of Bombus representation on identical plant-swap quartets."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components
from external_eupolltrait_plant_identity import focal_visits, primary_support
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, SOURCES, download
from eupolltrait_plant_swap import contrast_rows, _cross_distance, _quartet
from eupolltrait_plant_swap_summary import summarize


def compare(visits, traits, groups, discovery_components, monthly=False):
    visits=visits.dropna(subset=["month"]) if monthly else visits
    real,flow=contrast_rows(visits,traits,month=monthly)
    binary={k:float(k.split()[0].casefold()=="bombus") for k in traits}
    chan,flow2=contrast_rows(visits,binary,month=monthly)
    assert flow==flow2
    keys=["study","year"]+(["month"] if monthly else [])+["site_a","site_b","plant_a","plant_b"]
    assert real[keys].equals(chan[keys])
    parent=summarize(real,groups,monthly)
    all_plants=summarize(chan,groups,monthly)
    same_genus=chan.plant_a.str.split().str[0].eq(chan.plant_b.str.split().str[0])
    separated=chan.loc[~chan.study.map(groups).isin(discovery_components)]
    # An identity match is different from a relative loss experiment. Preserve
    # all zero contrasts and signed gains, not just pairs differing in Bombus.
    return {"flow":flow,"parent_itd":parent,"all_plants":all_plants,
            "support_checks":primary_support({"all_plants":all_plants}),
            "congeneric_descriptive":summarize(chan.loc[same_genus],groups,monthly),
            "different_genera_descriptive":summarize(chan.loc[~same_genus],groups,monthly),
            "excluding_discovery_components_descriptive":summarize(separated,groups,monthly)}


def self_test():
    # Binary distance |x-y| is the mixed-class probability for independent
    # draws from the two species sets. Same-minus-swap identity is exact.
    values=np.array([1.,1.,0.,0.,1.,0.,1.,0.])
    distance=_cross_distance(values)
    a,b,c,d=map(frozenset,([0,1],[2,3],[4,5],[6,7]))
    x,y,z,w=[values[list(v)].mean() for v in (a,b,c,d)]
    same,swap,*_=_quartet(a,b,c,d,distance)
    assert abs((swap-same)-(x-y)*(z-w))<1e-12
    d=frozenset([7]);w=0.
    same,swap,*_=_quartet(a,b,c,d,distance)
    assert abs((swap-same)-(x-y)*(z-w))<1e-12 and swap>same
    s,t,*_=_quartet(a,b,d,c,distance)
    assert abs(s-swap)<1e-12 and abs(t-same)<1e-12
    # Equal plant shares and complete binary separation are retained.
    assert _quartet(a,b,c,frozenset([6,7]),distance)[:2]==(.5,.5)
    print("FD_BOMBUS_PLANT_IDENTITY_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,meta,pins=load_traits();traits,selection=corrected_traits(m,"bee")
    with TemporaryDirectory() as td:
        w=Path(td);npins={}
        for f,(sha,blob) in SOURCES.items():npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False)
        assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        keys,audit=scope(md);mp,ma=components(md)
        val,_=prepare_network(raw,md,eligible_study_year=keys);disc,_=prepare_network(raw,md)
        assert set(val.Study_id).isdisjoint(set(disc.Study_id))
        v,vi=focal_visits(val,traits,tax);d,di=focal_visits(disc,traits,tax)
        assert vi["trait_linked_rows"]==438950 and di["trait_linked_rows"]==45164
        dc={mp[s] for s in disc.Study_id.unique()}
        annual=compare(v,traits,mp,dc)
        assert annual["parent_itd"]["support"]["quartets"]==23633
        assert abs(annual["parent_itd"]["estimate"]["gain"]-.136)<.002
        assert abs(annual["parent_itd"]["estimate"]["percent"]-19.6)<.1
        monthly=compare(v,traits,mp,dc,monthly=True)
        discovery=compare(d,traits,mp,dc)
        checks=annual["support_checks"]
        result={"source_pins":pins,"network_source_pins":npins,"selection":selection,
                "scope_audit":audit,"metadata_components":ma,"intake":{"validation":vi,"discovery":di},
                "primary_validation_annual":annual,"validation_month_descriptive":monthly,
                "discovery_annual_descriptive":discovery,"primary_supported":all(checks.values()),
                "scope":"Post-result same-four-roster reciprocal plant identity contrast using binary Bombus labels; primary same-plant versus swapped mixed-pair probability. Exact original parent quartet support, no causal loss, pollination, independent replication or island-specific claim."}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
        print("FD_BOMBUS_PLANT_IDENTITY_RESULT",json.dumps(result,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
