#!/usr/bin/env python3
"""Matched floral-symmetry contrasts of plant-specific Bombus representation."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components, cluster_infer
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, SOURCES, download
from external_eupolltrait_floral_symmetry import (
    STRICT, SITES, PAIR, STATES, flower_source, prepare_roles,
    paired_contexts, paired_summary, shared_calendar, panel,
)
from eupolltrait_plant_swap import contrast_rows
from eupolltrait_matched_alternatives import matched_alternatives


def crossed_annual(roles, groups):
    """Equal focal plant/year/study weights; crossed survey-component/genus interval."""
    matched = paired_contexts(roles).reset_index()
    assert "month" not in matched
    if matched.empty:
        return {"status":"no_matched_contexts","supported":False}
    frame = matched.rename(columns={"focal":"plant",
        "same_symmetry":"size_obs","opposite_symmetry":"size_null"})
    # focal_visits already verified and normalized exact binomials to lowercase.
    # cluster_infer revalidates names using a capitalized genus, so restore ONLY
    # that presentation convention and assert round-trip identity. No new names
    # are accepted, dropped or synonymized here.
    from external_floral_replication_intake import name as exact_name
    original = frame.plant.copy()
    assert original.map(lambda s: isinstance(s,str) and s==s.casefold()).all()
    frame["plant"] = original.str[0].str.upper() + original.str[1:]
    assert frame.plant.map(exact_name).equals(original)
    frame["size_gain"] = frame.size_null-frame.size_obs
    result = cluster_infer(frame,groups)
    assert result.get("comparisons")==len(frame), "unexpected loss of exact focal names"
    # The inherited names 'observed' and 'null' refer here to gains with
    # same- and opposite-symmetry alternatives, NOT a network null.
    if "observed" in result:
        result["same_symmetry_gain"] = result.pop("observed")
        result["opposite_symmetry_gain"] = result.pop("null")
    return result


def annual_panel(rows, labels, families, groups, diagnostics=False):
    roles, coverage = prepare_roles(rows,labels,families)
    out={"coverage":coverage,
         "crossed":crossed_annual(roles,groups),
         "survey_group_only_descriptive":paired_summary(roles,groups)}
    a,b=out["crossed"],out["survey_group_only_descriptive"]
    if b["difference"] is not None:
        assert abs(a["estimate"]-b["difference"])<1e-10
        assert a["comparisons"]==b["contexts"]
    if diagnostics:
        known=roles.dropna(subset=["focal_family","alternative_family"])
        assert len(known)==len(roles)
        out["different_family_alternatives_descriptive"]=crossed_annual(
            known.loc[known.focal_family.ne(known.alternative_family)],groups)
        out["exact_alternative_family_descriptive"]=paired_summary(known,groups,exact_family=True)
        # Delete a family from both roles, re-match alternatives and retain
        # the complete set of deletions (including unsupported ones).
        deletions=[]
        for f in sorted(set(known.focal_family)|set(known.alternative_family)):
            reduced=known.loc[known.focal_family.ne(f)&known.alternative_family.ne(f)]
            estimate=paired_summary(reduced,groups)
            deletions.append({"family":f,"contexts":estimate["contexts"],"groups":estimate["groups"],
                              "difference":estimate["difference"]})
        out["family_deletions_descriptive"]=deletions
    return out


def pair_rows(vis,traits,monthly=False):
    source=vis.dropna(subset=["month"]) if monthly else vis
    real,flow=contrast_rows(source,traits,month=monthly)
    binary={k:float(k.split()[0].casefold()=="bombus") for k in traits}
    channel,flow2=contrast_rows(source,binary,month=monthly)
    keys=SITES+(["month"] if monthly else [])+PAIR
    assert flow==flow2 and real[keys].equals(channel[keys])
    return real,channel,flow


def self_test():
    keys=SITES+PAIR+["same","swapped"]
    rows=pd.DataFrame([
        ("s",1,(1,1),(2,2),"alba minor","beta major",.2,.3),
        ("s",1,(1,1),(2,2),"alba minor","gamma major",.1,.5),
        ("t",1,(1,1),(2,2),"alba minor","beta major",.1,.2),
        ("t",1,(1,1),(2,2),"alba minor","gamma major",.2,.2),
    ],columns=keys)
    labels={"alba minor":"radial","beta major":"radial","gamma major":"bilateral"}
    families={"alba minor":"x","beta major":"y","gamma major":"z"}
    mp={"s":"s","t":"t"}
    out=annual_panel(rows,labels,families,mp,diagnostics=True)
    z=out["crossed"]
    assert np.isclose(z["same_symmetry_gain"],.1)
    assert np.isclose(z["opposite_symmetry_gain"],.2)
    assert np.isclose(z["estimate"],.1) and not z["supported"]
    assert z["comparisons"]==2
    assert annual_panel(rows,{},families,mp)["crossed"]["status"]=="no_matched_contexts"
    print("FD_BOMBUS_SYMMETRY_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,meta,pins=load_traits();traits,selection=corrected_traits(m,"bee")
    with TemporaryDirectory() as td:
        w=Path(td);labels,families,fpins=flower_source(w);npins={}
        for f,(sha,blob) in SOURCES.items():npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False)
        assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str);keys,audit=scope(md);mp,ma=components(md)
        dc={mp[s] for s in audit["discovery_study_ids"]}
        results={}
        for label,eligible in (("validation",keys),("discovery",None)):
            d,na=prepare_network(raw,md,eligible_study_year=eligible)
            vis,intake=focal_visits(d,traits,tax)
            real,channel,flow=pair_rows(vis,traits)
            expected={"validation":23633,"discovery":1210}[label]
            assert len(real)==len(channel)==expected
            parent=panel(real,labels[STRICT],families,mp)
            if label=="validation":
                assert parent["matched"]["contexts"]==1613
                assert abs(parent["matched"]["difference"]-.146)<.002
            res={"intake":intake,"network_name_audit":na,"flow":flow,"parent_itd_matched":parent,
                 "strict_annual":annual_panel(channel,labels[STRICT],families,mp,diagnostics=label=="validation"),
                 "all_labels_descriptive":annual_panel(channel,labels["all_publisher_binary"],families,mp),
                 "matched_genus_alternatives_descriptive":matched_alternatives(channel,mp)}
            if label=="validation":
                res["excluding_discovery_components_descriptive"]=annual_panel(
                    channel.loc[~channel.study.map(mp).isin(dc)],labels[STRICT],families,mp)
                mr,mc,mflow=pair_rows(vis,traits,monthly=True)
                assert len(mc)==4172
                res["same_month_descriptive"]=panel(mc,labels[STRICT],families,mp)
                res["identical_annual_month_contexts_descriptive"]=shared_calendar(channel,mc,labels[STRICT],families,mp)
            results[label]=res
            print("FD_BOMBUS_SYMMETRY_PANEL",label,json.dumps(
                {"strict_annual":res["strict_annual"],"parent_itd":parent["matched"]},allow_nan=False),flush=True)
        result={"source_pins":pins,"network_source_pins":npins,"flower_source_pins":fpins,"selection":selection,
                "scope_audit":audit,"metadata_components":ma,"panels":results,
                "primary_supported":results["validation"]["strict_annual"]["crossed"]["supported"],
                "scope":"Single directional post-result test: opposite minus same floral-symmetry alternative binary Bombus matching gain, within identical focal plant/site-pair context. Crossed survey-component x focal genus primary; all alternative scopes descriptive. Same published European networks, no causal trait effect, independent replication, pollination or island claim."}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
        print("FD_BOMBUS_SYMMETRY_RESULT",json.dumps(result,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
