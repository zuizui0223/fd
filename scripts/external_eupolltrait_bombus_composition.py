#!/usr/bin/env python3
"""Exact binary Bombus-pair composition accounting on unchanged full bee webs."""
import argparse
import json
import pathlib
import tempfile
import numpy as np
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits, network, stratified, decompose, MIN_ACCEPT
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components, cluster_infer
from external_euppollnet_spatial_scaling import assign_genus, fixed_weights
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, SOURCES, download

TYPES = {"neither":0, "mixed":1, "both_bombus":3}
KEYS = ["study","year","plant","site_a","site_b"]


def compare(a,b,sa,sb,T,B):
    c,d=stratified(a,b,T,B,2)
    C=np.zeros(4,dtype=np.int64);D=np.zeros(4);hits=np.zeros(4,dtype=np.int64)
    halves=[0,0];h=len(a&b)
    for k,(x,y) in enumerate(zip(sa,sb)):
        assert len(x)==len(a) and len(y)==len(b)
        if len(x&y)!=h:continue
        cc,dd=stratified(x,y,T,B,2)
        assert cc.sum()==c.sum()
        C+=cc;D+=dd;hits+=cc>0;halves[int(k>=len(sa)//2)]+=1
    n=sum(halves)
    if n<MIN_ACCEPT or min(halves)<10:return {"accepted":n,"eligible":False}
    out=decompose(c,d,C,D,hits,n,2)
    out.update(accepted=n,eligible=True)
    p=c/c.sum();q=C/C.sum()
    obs=d/c.sum();null=D/C.sum()
    for label,i in TYPES.items():
        out.update({label+"_obs_mass":float(p[i]),label+"_null_mass":float(q[i]),
                    label+"_net_gain":float(null[i]-obs[i])})
    assert abs(sum(out[k+"_net_gain"] for k in TYPES)-out["size_gain"])<1e-10
    if out["family_standardization_eligible"]:
        mu=np.divide(D,C,out=np.zeros_like(D),where=C>0)
        for label,i in TYPES.items():
            out[label+"_composition_gain"]=float((q[i]-p[i])*mu[i])
            out[label+"_within_gain"]=float(p[i]*mu[i]-obs[i])
        for suffix,old in (("_composition_gain","family_composition_gain"),("_within_gain","family_standardized_size_gain")):
            assert abs(sum(out[k+suffix] for k in TYPES)-out[old])<1e-10
    return out


def infer_metric(r,mp,obs,null,gain):
    if r.empty:return {"status":"no_rows","supported":False}
    return cluster_infer(r[KEYS+[obs,null,gain]].rename(columns={obs:"size_obs",null:"size_null",gain:"size_gain"}),mp)


def aggregate(r,cols):
    if r.empty:return {}
    q=r.groupby(["study","year","plant","genus"],as_index=False)[cols].mean()
    w=fixed_weights(q)
    return {c:float(np.average(q[c],weights=w)) for c in cols}


def panel(rows,mp):
    r,audit=assign_genus(rows)
    if r.empty:return {"status":"no_exact_rows","primary_supported":False}
    s=r.loc[r.family_standardization_eligible].copy()
    basic=[k+suffix for k in TYPES for suffix in ("_obs_mass","_null_mass","_net_gain")]
    out={"name_audit":audit,"parent_cross":cluster_infer(r,mp),
         "all_pair_type_accounting":aggregate(r,basic),
         "common_support_pairs":len(s),"excluded_pairs":len(r)-len(s),
         "common_support_fraction":len(s)/len(r),"primary_supported":False}
    assert abs(sum(out["all_pair_type_accounting"][k+"_net_gain"] for k in TYPES)-out["parent_cross"]["estimate"])<1e-10
    if s.empty:return out
    out["common_support_total"]=cluster_infer(s,mp)
    out["composition"]=infer_metric(s,mp,"size_null_at_observed_family_mix","size_null","family_composition_gain")
    out["within_pair_type"]=infer_metric(s,mp,"size_obs","size_null_at_observed_family_mix","family_standardized_size_gain")
    out["common_pair_type_accounting"]=aggregate(s,basic+[k+suffix for k in TYPES for suffix in ("_composition_gain","_within_gain")])
    assert abs(out["composition"]["estimate"]+out["within_pair_type"]["estimate"]-out["common_support_total"]["estimate"])<1e-10
    out["primary_supported"]=out["composition"]["supported"]
    return out


def self_test():
    T=np.array([0.,1.,4.,5.]);B=np.array([0,0,1,1])
    a,b={0,1},{2,3};x,y={0,2},{1,3}
    n=max(40,MIN_ACCEPT+2)
    z=compare(a,b,[x]*n,[y]*n,T,B)
    assert z["eligible"] and z["family_standardization_eligible"]
    assert np.isclose(z["mixed_obs_mass"],1.) and np.isclose(z["mixed_null_mass"],.5)
    assert np.isclose(z["size_gain"],-1.5) and np.isclose(z["family_composition_gain"],-1.5)
    assert np.isclose(z["family_standardized_size_gain"],0.)
    z=compare(a,b,[x]*n,[y]*n,T,np.zeros(4,dtype=int))
    assert z["family_standardization_eligible"] and np.isclose(z["family_composition_gain"],0.)
    z=compare(a,b,[x]*n,[y]*n,T,np.array([0,1,0,1]))
    assert z["eligible"] and not z["family_standardization_eligible"]
    assert not compare(a,b,[a]*n,[a]*n,T,B)["eligible"]
    print("FD_EUPOLLTRAIT_BOMBUS_COMPOSITION_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,meta,pins=load_traits();tab,selection=corrected_traits(m,"bee")
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);npins={}
        for f,(sha,blob) in SOURCES.items():npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False)
        assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        keys,audit=scope(md);mp,ma=components(md);dc={mp[s] for s in audit["discovery_study_ids"]}
        out={}
        for label,elig in (("validation",keys),("discovery",None)):
            d,na=prepare_network(raw,md,eligible_study_year=elig)
            fm=tax.set_index("name").family.to_dict()
            q=d.loc[d.group.eq("bee")&d.name.isin(tab)&d.name.map(fm).eq(d.family)]
            names=sorted(q.name.unique());T=np.array([tab[k] for k in names])
            B=np.array([int(k.split()[0].casefold()=="bombus") for k in names],dtype=int)
            def pair_fn(a,b,sa,sb,tt,F,K):
                assert np.array_equal(T,tt)
                return compare(a,b,sa,sb,tt,B)
            rows,diag=network(d,tab,"bee",tax,pair_fn=pair_fn)
            main=panel(rows,mp)
            expected_n,expected_gain={"validation":(19618,.10953097474723927),"discovery":(1261,.11064886953661242)}[label]
            assert main["parent_cross"]["comparisons"]==expected_n and abs(main["parent_cross"]["estimate"]-expected_gain)<1e-10
            # Freeze the parent focal-name admissibility before subsetting.
            valid,_=assign_genus(rows)
            out[label]={"network":diag,"name_audit":na,"bombus_species":int(B.sum()),
                        "primary_panel":main,"both_exclusive_ge2_descriptive":panel(valid.loc[valid.min_exclusive.ge(2)],mp)}
            if label=="validation":out[label]["excluding_discovery_components_descriptive"]=panel(valid.loc[~valid.study.map(mp).isin(dc)],mp)
            print("FD_EUPOLLTRAIT_BOMBUS_COMPOSITION_PANEL",label,json.dumps(out[label],allow_nan=False),flush=True)
        result={"source_pins":pins,"network_source_pins":npins,"selection":selection,"scope_audit":audit,"metadata_components":ma,
                "panels":out,"primary_supported":out["validation"]["primary_panel"]["primary_supported"],
                "scope":"Same full-web parent and shared-count null. Binary Bombus-status pair composition component is the sole directional primary. Exact common-support accounting, not causal exclusion or mediation. Non-Bombus and general tail failures preserved; no new independent replication, island or effective pollination claim."}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
        print("FD_EUPOLLTRAIT_BOMBUS_COMPOSITION_RESULT",json.dumps(result,allow_nan=False),flush=True)


if __name__=="__main__":main()
