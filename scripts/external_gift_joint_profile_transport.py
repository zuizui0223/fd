#!/usr/bin/env python3
"""External publisher-only joint versus marginal floral profile transport.

Known target genus composition; geography-block and exact-name embargo.
No inferred direct-evidence status or causal inference.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import external_gift_native_flora_roster as roster
from external_gift_floral_replication_coverage import source_tables

PLAN_SHA = "8945ce01bd1b5a9294fe18ee570ec6ed9d207e93363c70ec3732ffe013f3c935"
REGIONS = ("north", "tropical", "south")
PAIRS = ("flower_colour_symmetry", "flower_shape_symmetry")
SPECS = (
    ("primary", "unannotated_without_four_families", roster.SCOPES[0], 10),
    ("n5", "unannotated_without_four_families", roster.SCOPES[0], 5),
    ("unannotated", "unannotated", roster.SCOPES[0], 10),
    ("publisher_binary", "all_publisher_binary", roster.SCOPES[0], 10),
    ("strict_native", "unannotated_without_four_families", roster.SCOPES[1], 10),
)
ALPHA = 5.
DRAWS = 499
SEED = 20261129

# Strict lexical correspondence only: not every NHM shape label is
# homologous to a whole-flower accessibility category. Exclude ambiguous
# ligulate/calyciform, and black/grey rather than assign a direction.
COLOUR = {**dict.fromkeys(("white", "green", "brown"), 1),
          **dict.fromkeys(("red", "pink", "blue", "violet", "yellow", "orange"), 0)}
SHAPE = {"rotate": 1, "tubular": 0, "campanulate": 0, "urceolate": 0,
         "infundibuliform": 0}
SYMMETRY = {"radial": 1, "bilateral": 0}


def pair_values(nhm, wang, endpoint):
    key, mapping = ("flower colour", COLOUR) if endpoint == PAIRS[0] else ("flower shape", SHAPE)
    a = nhm[key]
    return {s: (mapping[a[s]], SYMMETRY[wang[s]])
            for s in sorted(a.keys() & wang.keys())
            if a[s] in mapping and wang[s] in SYMMETRY}


def independent(p):
    a = p[..., 2] + p[..., 3]
    b = p[..., 1] + p[..., 3]
    return np.stack([(1-a)*(1-b), (1-a)*b, a*(1-b), a*b], axis=-1)


def association(p):
    return p[..., 3] - (p[..., 2]+p[..., 3])*(p[..., 1]+p[..., 3])


def fit_profiles(c, genus, allowed):
    prior = (c[allowed].sum(0)+.5)/(len(allowed)+2.)
    count = np.bincount(genus[allowed], minlength=int(genus.max())+1)
    s = np.zeros((len(count), 4))
    np.add.at(s, genus[allowed], c[allowed])
    joint = (s+ALPHA*prior)/(count[:,None]+ALPHA)
    indep = independent(joint)
    assert np.allclose(joint.sum(1),1) and np.allclose(indep.sum(1),1)
    assert np.allclose(joint[:,2:].sum(1),indep[:,2:].sum(1))
    assert np.allclose(joint[:,[1,3]].sum(1),indep[:,[1,3]].sum(1))
    return indep, joint, count


def scores(q, p):
    return np.stack([np.sum((p-q[:,None,:])**2,axis=2),
                     -np.sum(q[:,None,:]*np.log(p),axis=2),
                     (association(p)-association(q)[:,None])**2],axis=-1)


def evaluate(plan, data, values, spec, endpoint):
    label, sym_scope, native_scope, nmin = spec
    names = sorted(values)
    base = {"scope":label,"symmetry_scope":sym_scope,"native_scope":native_scope,
            "minimum_carriers":nmin,"pair":endpoint,"global_pair_carriers":len(names)}
    if not names:
        return [base|{"region":r,"status":"no_carriers"} for r in REGIONS]
    index = {s:i for i,s in enumerate(names)}
    c = np.eye(4)[np.array([2*values[s][0]+values[s][1] for s in names])]
    _,genus = np.unique([s.split()[0] for s in names],return_inverse=True)
    def ids(ns):
        return np.array(sorted(index[s] for s in ns if s in index),dtype=int)
    # Embargo across all available loose-native target checklists in the block,
    # including islands below the evaluation threshold. Strict-native
    # sensitivity still excludes all these names from all donor groups.
    groups = {}
    embargo = {}
    candidates = []
    for p in plan:
        if p["target"] not in data:
            continue
        b = p["block"]
        all_ids = ids(data[p["target"]][roster.SCOPES[0]])
        target = ids(data[p["target"]][native_scope])
        groups.setdefault(b,set()).update(target.tolist())
        embargo.setdefault(b,set()).update(all_ids.tolist())
        if len(target)>=nmin:
            candidates.append((p["region"],b,target))
    groups = {b:np.array(sorted(v),dtype=int) for b,v in groups.items()}
    embargo = {b:np.array(sorted(v),dtype=int) for b,v in embargo.items()}
    n = len(candidates)
    q = np.array([c[v].mean(0) for _,_,v in candidates]).reshape(n,4)
    pred = np.full((n,2,4),np.nan)
    unk = np.full(n,np.nan)
    donor = np.full(n,np.nan)
    donor_blocks = np.full(n,np.nan)
    blocks = np.array([b for _,b,_ in candidates],dtype=str)
    regions = np.array([r for r,_,_ in candidates],dtype=str)
    for b in np.unique(blocks):
        take = np.flatnonzero(blocks==b)
        ban = embargo[b]
        other = [np.setdiff1d(v,ban) for k,v in groups.items() if k!=b]
        other = [v for v in other if len(v)]
        if len(other)<10:
            continue
        allowed = np.unique(np.concatenate(other))
        if len(allowed)<100:
            continue
        assert not np.intersect1d(allowed,ban).size
        ip,jp,count = fit_profiles(c,genus,allowed)
        for i in take:
            target = candidates[i][2]
            assert np.all(np.isin(target,ban))
            g = genus[target]
            pred[i] = np.stack([ip[g].mean(0),jp[g].mean(0)])
            unk[i] = (count[g]==0).mean()
            donor[i] = len(allowed)
            donor_blocks[i] = len(other)
    valid = np.isfinite(pred).all(axis=(1,2))
    if valid.any():
        p = pred[valid]
        assert np.allclose(p[:,0,2:].sum(1),p[:,1,2:].sum(1))
        assert np.allclose(p[:,0,[1,3]].sum(1),p[:,1,[1,3]].sum(1))
    rows = []
    for region in REGIONS:
        take = np.flatnonzero(regions==region)
        b = blocks[take]
        row = base|{"region":region,"eligible_targets":len(take),
                    "blocks":len(set(b)),"scored_targets":int(valid[take].sum()),
                    "status":"insufficient_target_support"}
        # Same regional support rule as the internal prediction audit.
        if len(take)<50 or len(set(b))<10:
            rows.append(row);continue
        if not valid[take].all():
            row["status"]="incomplete_fold_support"
            rows.append(row);continue
        err = scores(q[take],pred[take])
        gain = err[:,0]-err[:,1]
        by = np.stack([gain[b==k].mean(0) for k in np.unique(b)])
        rng = np.random.default_rng(SEED)
        boot = by[rng.integers(len(by),size=(DRAWS,len(by)))].mean(1)
        acc = np.zeros((len(c),2))
        freq = np.zeros(len(c))
        for i in take:
            ii = candidates[i][2]
            p = pred[i]
            sq = np.sum((p[None,:,:]-c[ii,None,:])**2,axis=2)
            ll = -c[ii]@np.log(p).T
            acc[ii] += np.column_stack([sq[:,0]-sq[:,1],ll[:,0]-ll[:,1]])
            freq[ii] += 1
        t = freq>0
        tax = acc[t]/freq[t,None]
        g = genus[t]
        gen = np.stack([tax[g==v].mean(0) for v in np.unique(g)])
        row.update({"status":"fit",
                    "block_equal_gain":by.mean(0).tolist(),
                    "target_equal_gain":gain.mean(0).tolist(),
                    "fixed_fold_range_025_975":np.quantile(boot,[.025,.975],axis=0).T.tolist(),
                    "block_positive_fraction":(by>0).mean(0).tolist(),
                    "model_means":err.mean(0).tolist(),
                    "species_equal_gain":tax.mean(0).tolist(),
                    "genus_equal_gain":gen.mean(0).tolist(),
                    "distinct_scored_species":int(t.sum()),"distinct_scored_genera":len(gen),
                    "unknown_genus_mass_mean":float(unk[take].mean()),
                    "donor_species_min_median_max":np.quantile(donor[take],[0,.5,1]).tolist(),
                    "donor_blocks_min":int(donor_blocks[take].min())})
        rows.append(row)
    return rows


def self_test():
    p = np.array([.45,.05,.05,.45])
    assert np.allclose(independent(p),.25) and np.isclose(association(p),.2)
    v = np.array([[.81,.09,.09,.01],[.01,.09,.09,.81]])
    assert np.allclose(independent(v),v)
    assert association(v.mean(0))>.1
    c = np.eye(4)[np.tile([0,0,3,3,1],30)]
    g = np.repeat([0,1,2],50)
    a,b,count = fit_profiles(c,g,np.arange(100))
    assert count[2]==0 and np.isclose(association(a[2]),0)
    assert np.allclose(scores(b,b[:,None,:])[:,0,0],0)
    assert pair_values({"flower colour":{"a a":"white","b b":"grey"}},
                       {"a a":"radial","b b":"bilateral"},PAIRS[0])=={"a a":(1,1)}
    # Synthetic target/donor split with block-disjoint names, including one
    # small target list that must still enter the embargo.
    values = {}
    data = {}
    plan = []
    for block in range(12):
        ns = {f"gen{block%3} sp{block}_{i}" for i in range(12)}
        for i,s in enumerate(sorted(ns)):
            values[s] = (i%2,i%2)
        for j in range(5):
            k=f"{block}_{j}"
            data[k]={roster.SCOPES[0]:ns,roster.SCOPES[1]:ns}
            plan.append({"target":k,"region":"north","block":str(block)})
    result=evaluate(plan,data,values,SPECS[0],PAIRS[0])
    assert result[0]["status"]=="fit" and result[0]["eligible_targets"]==60
    assert result[0]["block_equal_gain"][0]>0
    print("EXTERNAL_JOINT_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:
        self_test();return
    roster.LIMIT=288
    plan,data,roster_info=roster.cohort()
    assert len(plan)==288 and roster_info["plan_sha256"]==PLAN_SHA,"metadata cohort changed"
    # Require complete retrieved target rosters, not target replacement.
    assert all(v["target"] in data for v in plan),"missing target checklist"
    _,source,nhm,wang=source_tables(include_values=True)
    rows=[]
    for spec in SPECS:
        for endpoint in PAIRS:
            values=pair_values(nhm,wang[spec[1]],endpoint)
            r=evaluate(plan,data,values,spec,endpoint)
            rows.extend(r)
            for v in r:
                print("EXTERNAL_JOINT_PANEL "+json.dumps(v,allow_nan=False),flush=True)
    assert len(rows)==30
    summary={}
    for spec in SPECS:
        v=[x for x in rows if x["scope"]==spec[0] and x["status"]=="fit"]
        summary[spec[0]]={"fit":len(v),"planned":6,
                         "positive_both_proper_score_gains":sum(min(x["block_equal_gain"][:2])>0 for x in v),
                         "positive_both_fixed_fold_lower_ranges":sum(min(y[0] for y in x["fixed_fold_range_025_975"][:2])>0 for x in v)}
    out={"owner":"fd","metadata_plan_sha256":PLAN_SHA,
         "source_pins":source["source_pins"],
         "metadata_pins":roster_info["metadata_pins"],
         "retrieved_targets":len(plan),"summary":summary,"panels":rows,
         "metrics":["profile_squared_error","log_loss","association_squared_error"],
         "models":["independent","joint"],
         "warning":"External publisher-only GIFT native lists, NHM lexical traits and Wang coded symmetry; underlying literature or species may overlap other studies, unannotated is not direct evidence. Known target genus and carrier support; geographic block holdout with exact-name embargo across available loose-native lists, not prospective establishment. Fixed-fold ranges descriptive; no verified coast distance and no isolation slope. No raw taxon rows exported."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("EXTERNAL_JOINT_COMPLETE "+json.dumps(summary,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
