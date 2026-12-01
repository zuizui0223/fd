#!/usr/bin/env python3
"""Hummingbird local distinct-pair bill dispersion; published external-only data."""
import argparse
import collections
import io
import json
from pathlib import Path, PurePosixPath
import re
import zipfile
import numpy as np
import pandas as pd

from external_hummingbird_v2_intake import get, table, matrix, norm
from external_euppollnet_curveball import simulate, DRAWS, SEED
from external_eupolltrait_local_dispersion import distinct_dispersion, sampled_dispersion
from external_eupolltrait_provenance import cluster_infer
from external_euppollnet_spatial_scaling import assign_genus

PINS={
  "1_networks.zip": "18a7a5e42d0dfe0a32858bdd4569d7bb3b66b0567249f8ec51aa565584a55622",
  "hummingbirdTraits.csv": "f9137be677f9496ca68c27b625ad310eda02da1ccb43aadba7107e674378ebdc",
  "networkMetadata.csv": "80e4c572de8ddb6110dbb3789e956fe69d991f07d8d3142b9bef6dc4b3617359",
  "plantTraitsIntroduced.csv": "593c59de8e6a5bb365935fb3bb7fe0cf35fb8364e7a4b375fc91e4188d181991"
}
REGIONS={
    "lowland south america":"Lowland South America",
    "andes":"Andes",
    "north & central america":"North & Central America",
    "central & north america":"North & Central America",
    "north and central america":"North & Central America",
    "caribbean islands":"Caribbean islands",
    "caribbean":"Caribbean islands",
    "north and central":"North & Central America",
}
UNRESOLVED={"sp","spp","cf","aff","indet","unknown","unidentified","species","agg","aggr","nr"}


def valid_binomial(s):
    # Original matrix parser uses lower-case exact normalized keys.
    if not re.fullmatch(r"[a-z][a-z-]* [a-z][a-z-]*",s):return None
    if set(s.split())&UNRESOLVED:return None
    return s[0].upper()+s[1:]


def source_metadata(f):
    assert len(f)==106
    assert {"network","region","reference","latitude","longitude"}<=set(f)
    n=pd.to_numeric(f.network,errors="coerce")
    assert n.notna().all() and np.isfinite(n).all() and n.eq(np.floor(n)).all()
    f=f.copy();f["id"]=n.astype(int);assert f.id.is_unique
    f["ref"]=f.reference.str.strip().str.casefold().str.split().str.join(" ")
    assert f.ref.ne("").all()
    f["region_raw"]=f.region.str.strip()
    # Use explicit publisher region strings; aliases only of documented four regions.
    f["region"]=f.region_raw.map(norm).map(REGIONS)
    print("FD_HUMMINGBIRD_REGION_LABELS",json.dumps(f.region_raw.value_counts().to_dict()),flush=True)
    if f.region.isna().any() or f.region.nunique()!=4:raise ValueError("Unresolved region labels")
    f["lat"]=pd.to_numeric(f.latitude,errors="coerce")
    f["lon"]=pd.to_numeric(f.longitude,errors="coerce")
    assert f.lat.between(-90,90).all() and f.lon.between(-180,180).all()
    return f


def groups(meta):
    refs=sorted(meta.ref.unique());ids={r:str(i) for i,r in enumerate(refs)}
    mp={s:s for s in ids.values()}
    def root(s):
        while mp[s]!=s:
            mp[s]=mp[mp[s]];s=mp[s]
        return s
    for _,g in meta.groupby(["lat","lon"],sort=True):
        q=sorted({ids[r] for r in g.ref})
        if len(q)>1:
            for x in q[1:]:
                a,b=root(q[0]),root(x)
                if a!=b:mp[max(a,b)]=min(a,b)
    return ids,{s:root(s) for s in ids.values()}


def measured_traits(f):
    assert len(f)==181 and {"species","billLength"}<=set(f)
    names=f.species.map(norm)
    assert names.ne("").all() and names.is_unique
    v=pd.to_numeric(f.billLength,errors="coerce")
    good=v.notna()&np.isfinite(v)&v.gt(0)
    exact=names.map(valid_binomial).notna()
    tab={n:float(np.log2(x)) for n,x in zip(names[good&exact],v[good&exact])}
    return tab,{"source_species":len(names),"positive_finite_lengths":int(good.sum()),
                "exact_species_carriers":len(tab),"nonexact_positive_lengths":int((good&~exact).sum()),
                "length_range_source_units":[float(v[good&exact].min()),float(v[good&exact].max())]}


def prepare(raw,meta,tab):
    nets=[];seen=set();ids=set(meta.id);m=meta.set_index("id")
    counts=collections.Counter();regional={r:collections.Counter() for r in sorted(meta.region.unique())}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=[n for n in z.namelist() if PurePosixPath(n).suffix.lower()==".csv" and
               "__MACOSX" not in PurePosixPath(n).parts and not PurePosixPath(n).name.startswith(".")]
        assert len(names)==103
        for name in sorted(names):
            match=re.match(r"^(\d+)_",PurePosixPath(name).name)
            assert match
            net=int(match.group(1));assert net not in seen and net in ids
            seen.add(net);a=m.loc[net];rg=regional[a.region]
            counts["matrices"]+=1;rg["matrices"]+=1
            parsed,k=matrix(z.read(name));assert k==1 and parsed is not None
            plants,birds,x,_,_=parsed
            active=x>0
            keep=np.array([b in tab for b in birds],bool)
            counts["all_positive_links"]+=int(active.sum());rg["all_positive_links"]+=int(active.sum())
            q=active[:,keep];bb=np.array(birds,dtype=object)[keep]
            cp=q.any(axis=0);rp=q.any(axis=1)
            q=q[rp][:,cp];bb=bb[cp];pp=np.array(plants,dtype=object)[rp]
            rg["carrier_links"]+=int(q.sum())
            rg["max_carrier_birds"]=max(rg["max_carrier_birds"],len(bb))
            rg["active_bird_counts_"+str(len(bb))]+=1
            counts["carrier_links"]+=int(q.sum())
            if len(pp)<5 or len(bb)<5:
                counts["small_carrier_networks"]+=1;rg["small_carrier_networks"]+=1;continue
            rr=[set(np.flatnonzero(row).tolist()) for row in q]
            T=np.array([tab[b] for b in bb])
            nets.append((net,pp.tolist(),rr,T))
            counts["eligible_carrier_networks"]+=1;rg["eligible_carrier_networks"]+=1
    return nets,meta.loc[meta.id.isin(seen)].copy(),{"counts":dict(counts),
           "extra_metadata_ids":sorted(ids-seen),"matched_network_ids":len(seen),
           "regional":{r:dict(c) for r,c in regional.items()}}


def analyze(nets,m):
    ids,mp=groups(m);m=m.set_index("id")
    rng=np.random.default_rng(SEED);rows=[];diag=collections.Counter();reg={}
    gaps=[];moves=[]
    for net,plants,rr,T in nets:
        a=m.loc[net];c=reg.setdefault(a.region,collections.Counter())
        D=np.abs(T[:,None]-T[None,:])
        sims,info=simulate(rr,DRAWS,rng);moves.append(info["sample_changes"])
        if info["sample_changes"]==0:
            diag["frozen_networks"]+=1;c["frozen_networks"]+=1;continue
        diag["nonfrozen_networks"]+=1;c["nonfrozen_networks"]+=1
        for p,r,draws in zip(plants,rr,zip(*sims)):
            if len(r)<2:
                diag["single_visitor_focal_rows"]+=1;continue
            exact=valid_binomial(p)
            if exact is None:
                diag["nonexact_focal_rows"]+=1;continue
            obs=distinct_dispersion(r,D)
            v=sampled_dispersion(draws,D,D)[:,0]
            null=float(v.mean());gaps.append(abs(v[:DRAWS//2].mean()-v[DRAWS//2:].mean()))
            rows.append({"study":ids[a.ref],"year":0,"plant":exact,"site":int(net),
                         "region":a.region,"size_obs":obs,"size_null":null,"size_gain":null-obs})
    r=pd.DataFrame(rows,columns=["study","year","plant","site","region","size_obs","size_null","size_gain"])
    if len(r):
        r,na=assign_genus(r)
    else:na={"input_pairs":0,"exact_name_pairs":0,"colliding_exact_names":0}
    def summary(z,eq=False):
        if z.empty:return {"status":"no_rows","supported":False,"contributing_networks":0}
        out=cluster_infer(z,mp,equal_component=eq,site_columns=("study","year","site"))
        out["contributing_networks"]=int(z.site.nunique())
        out["supported"]=bool(out.get("supported",False) and out["contributing_networks"]>=30)
        if out.get("null",0)>0:out["relative_reduction"]=float(out["estimate"]/out["null"])
        return out
    panels={}
    for rg in sorted(m.region.unique()):
        z=r.loc[r.region.eq(rg)]
        # Regional estimates descriptive even if local sample gates happen to pass.
        p=summary(z)
        p["local_gate_passed"]=p.pop("supported",False)
        p["status_scope"]="descriptive_region_not_island_effect"
        p["diagnostics"]=dict(reg.get(rg,{}))
        p["reference_groups"]=int(m.loc[m.region.eq(rg),"ref"].nunique())
        panels[rg]=p
    return {"primary":summary(r),"equal_component_descriptive":summary(r,True),
        "region_descriptive":panels,"diagnostics":dict(diag),"name_audit":na,
        "source_groups":{"reference_labels":len(ids),"connected_reference_components":len(set(mp.values())),
                         "unique_recorded_coordinates":len(m[["lat","lon"]].drop_duplicates())},
        "median_sample_changes":float(np.median(moves)) if moves else None,
        "median_null_split_half_gap":float(np.median(gaps)) if gaps else None}


def self_test():
    f=pd.DataFrame({"species":["Bird one","Bird two","Bird sp"],"billLength":["2","4","1"]})
    assert valid_binomial("bird one")=="Bird one" and valid_binomial("bird sp") is None
    assert REGIONS[norm("Central & North America")]=="North & Central America"
    # Source-length log ratio invariant to common units.
    T=np.log2([1.,2.,4.]);D=np.abs(T[:,None]-T[None,:])
    assert distinct_dispersion({0,1,2},D)==4/3
    m=pd.DataFrame({"ref":["a","b","a","c"],"lat":[1.,1.,2.,3.],"lon":[2.,2.,3.,4.]})
    ids,mp=groups(m);assert mp[ids["a"]]==mp[ids["b"]] and mp[ids["a"]]!=mp[ids["c"]]
    print("FD_HUMMINGBIRD_LOCAL_BILL_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw={};receipts={}
    for name,h in PINS.items():
        b,r=get(name);assert r["sha256"]==h;raw[name]=b;receipts[name]=r
    m=source_metadata(table(raw["networkMetadata.csv"])[0])
    tab,ta=measured_traits(table(raw["hummingbirdTraits.csv"])[0])
    nets,m,sa=prepare(raw["1_networks.zip"],m,tab)
    print("FD_HUMMINGBIRD_LOCAL_BILL_SUPPORT",json.dumps({"trait_audit":ta,"support":sa},allow_nan=False),flush=True)
    result={"source_doi":"10.5281/zenodo.16760450","receipts":receipts,"trait_audit":ta,
            "support":sa,**analyze(nets,m),
            "scope":"Same local degree-conditioned estimand in another visitor group; region estimates descriptive, no island effect, actual pollination or causal claim; exact reference/coordinate components not certified independent studies."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_HUMMINGBIRD_LOCAL_BILL_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
