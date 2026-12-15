#!/usr/bin/env python3
"""Compare bumblebee-size matching on a plant and on other flowers at paired sites."""
import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import comb, log2
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from external_eupolltrait_bombus_replacement import CLOSE_FACTOR, TOL, minimum_weights, summarize
from eupolltrait_plant_swap_summary import DRAWS, SEED
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download


PER_SITE = ("focal", "background", "raw_focal", "raw_pool", "closer_elsewhere",
            "close_focal", "close_pool", "close_only_elsewhere", "uniform_nearest",
            "adjusted_nearest", "uniform_miss", "adjusted_miss")
CHANGE = ("focal", "background", "closer_elsewhere", "raw_focal", "raw_pool",
          "close_focal", "close_pool", "close_only_elsewhere","uniform_nearest",
          "adjusted_nearest","uniform_miss","adjusted_miss")
FIELDS = [f"{key}_{side}" for key in PER_SITE for side in ("p", "n")]
FIELDS += [f"{key}_change" for key in CHANGE] + ["focal_minus_background_change"]


def local_measures(focal_distances, background_distances, k):
    """Lists are sorted distances to one target. Distances need not be distinct."""
    def expected_minimum(distances):
        weights = minimum_weights(len(distances), k)
        return float(weights @ distances[:len(weights)])

    f, b = focal_distances[0], background_distances[0]
    nearest = min(f,b)
    limit = log2(CLOSE_FACTOR) + TOL
    return (expected_minimum(focal_distances), expected_minimum(background_distances),
            f, nearest, float(b < f-TOL), float(f <= limit), float(nearest <= limit),
            float(b <= limit and f > limit))


def union_baseline(pool_distances, focal_distances):
    """Exact baseline for a uniform subset of the full observed local species pool."""
    n,k = len(pool_distances),len(focal_distances)
    w = minimum_weights(n,k)
    expected = float(w @ pool_distances[:len(w)])
    tied = int(np.count_nonzero(pool_distances <= pool_distances[0] + TOL))
    miss = comb(n-tied,k)/comb(n,k)
    observed = float(focal_distances[0] > pool_distances[0] + TOL)
    return expected, focal_distances[0]-expected, miss, observed-miss


def background_bees(network, plants):
    if len(plants) < 3:
        return frozenset()
    return frozenset().union(*(network[plant] for plant in plants))


def panel(visits, traits, groups, monthly=False):
    period = ["Study_id","year"] + (["month"] if monthly else [])
    columns = period + ["Latitude","Longitude",PLANT,"name"]
    links = visits[columns].dropna().drop_duplicates()
    bombus = frozenset(s for s in traits if s.split()[0] == "bombus")
    records = []

    @lru_cache(maxsize=65000)
    def distances(target, roster):
        return np.sort([abs(traits[target]-traits[s]) for s in roster])

    for time, frame in links.groupby(period, sort=True):
        sites = []
        for point, observations in frame.groupby(["Latitude","Longitude"], sort=True):
            rosters = observations.groupby(PLANT).name.agg(frozenset).to_dict()
            if len(rosters) >= 5 and observations.name.nunique() >= 5:
                sites.append((point,rosters))
        for (site1, a),(site2, b) in combinations(sites,2):
            common = a.keys() & b.keys()
            for plant in sorted(common):
                has_a, has_b = bool(a[plant] & bombus), bool(b[plant] & bombus)
                if has_a == has_b:
                    continue
                p,n = (a,b) if has_a else (b,a)
                fp,fn = p[plant]-bombus,n[plant]-bombus
                if min(len(fp),len(fn)) < 2:
                    continue
                targets = sorted(p[plant] & bombus)
                other = common - {plant}
                for source, plants_p, plants_n in [
                        ("all",p.keys()-{plant},n.keys()-{plant}),("shared",other,other),
                        ("exclusive",p.keys()-{plant},n.keys()-{plant})]:
                    bg_p,bg_n = background_bees(p,plants_p),background_bees(n,plants_n)
                    bp,bn = bg_p-bombus,bg_n-bombus
                    if source=="exclusive":
                        bp,bn = bp-fp,bn-fn
                    if min(len(bp),len(bn)) < 5:
                        continue
                    k = min(map(len, (fp,fn,bp,bn)))
                    row = dict(zip(["study","year"] + (["month"] if monthly else []), time))
                    row.update(site1=site1,site2=site2,plant=plant,source=source,
                               both_detected=bool(bg_p & bombus) and bool(bg_n & bombus))
                    for side,focal,background in [("p",fp,bp),("n",fn,bn)]:
                        pool = focal | background
                        values = [local_measures(distances(t,focal),distances(t,background),k)
                                  + union_baseline(distances(t,pool), distances(t,focal)) for t in targets]
                        for key, mean in zip(PER_SITE, np.mean(values,axis=0)):
                            row[f"{key}_{side}"] = float(mean)
                    for key in CHANGE:
                        row[f"{key}_change"] = row[f"{key}_n"]-row[f"{key}_p"]
                    row["focal_minus_background_change"] = row["focal_change"]-row["background_change"]
                    records.append(row)
    keys = ["study","year"] + (["month"] if monthly else []) + ["site1","site2","plant","source","both_detected"]
    rows = pd.DataFrame.from_records(records,columns=keys+FIELDS)
    paired = ["focal_change","background_change","focal_minus_background_change"]
    return {name: summarize(sample,fields,groups) for name,sample,fields in [
        ("all_other_plants",rows[rows.source.eq("all")],FIELDS),
        ("shared_other_plants",rows[rows.source.eq("shared")],FIELDS),
        ("background_only_species",rows[rows.source.eq("exclusive")],paired),
        ("bombus_elsewhere_both",rows[rows.source.eq("all") & rows.both_detected.eq(True)],paired)]}


def self_test():
    f,b = np.array([0.5,0.8,0.9]),np.array([0.125,0.25,1.25])
    v = dict(zip(PER_SITE,local_measures(f,b,2)))
    assert abs(v["focal"]-0.6)<TOL and abs(v["background"]-1/6)<TOL
    assert v["raw_focal"]==0.5 and v["raw_pool"]==0.125 and v["closer_elsewhere"]==1
    assert v["close_focal"]==0 and v["close_only_elsewhere"]==1 and v["close_pool"]==1
    tied = local_measures(b,b,2)
    assert tied[4]==0 and tied[7]==0
    baseline = union_baseline(np.array([0.,0.,1.,2.]),np.array([1.,2.]))
    assert np.allclose(baseline,[1/6,5/6,1/6,5/6])
    traits = {"bombus one":3., "bee one":2.0, "bee two":2.25, "bee three":2.9,
              "bee four":1.0, "bee five":1.5}
    plants = ["one plant","two plant","three plant","four plant","five plant"]
    focal = ["bee one","bee two"]
    bg = list(traits)
    rows=[]
    for site in [1,2]:
        for i,plant in enumerate(plants):
            visitors = focal+(["bombus one"] if site==1 else []) if i==0 else bg
            rows.extend(("s",1,site,0,plant,bee) for bee in visitors)
    data=pd.DataFrame(rows+[rows[0]],columns=["Study_id","year","Latitude","Longitude",PLANT,"name"])
    result=panel(data,traits,{"s":"g"})
    assert result["all_other_plants"]==result["shared_other_plants"]
    assert result["bombus_elsewhere_both"]["plant_site_pairs"]==1
    assert result["background_only_species"]["plant_site_pairs"]==0
    out=result["all_other_plants"]
    assert out["plant_site_pairs"]==1 and out["metrics"]["focal_minus_background_change"]["estimate"]==0
    assert out["metrics"]["closer_elsewhere_n"]["estimate"]==1
    assert panel(data.assign(Latitude=-data.Latitude),traits,{"s":"g"})==result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test",action="store_true")
    parser.add_argument("--out",type=Path)
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required")
    taxonomy, measurements, _, bee_pins = load_traits()
    traits, _ = corrected_traits(measurements,"bee")
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        net_pins={k:download(BASE+k,folder/k,sha,5_000_000,blob) for k,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(folder/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        metadata=pd.read_csv(folder/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    groups,_=components(metadata)
    keys,_=scope(metadata)
    out={"source_pins":{"bee_traits":bee_pins,"network":net_pins},
         "bootstrap":{"seed":SEED,"draws":DRAWS},"size_match_factor":CLOSE_FACTOR}
    used=set()
    for cohort,selection in [("validation",keys),("discovery",None)]:
        network,_=prepare_network(raw,metadata,eligible_study_year=selection)
        assert used.isdisjoint(network.Study_id)
        used.update(network.Study_id)
        vis,_=focal_visits(network,traits,taxonomy)
        out[cohort]=panel(vis,traits,groups)
        if cohort=="validation":
            out["validation_same_month"]=panel(vis,traits,groups,monthly=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("FD_EUPOLLTRAIT_BOMBUS_POOL_RESULT",json.dumps(out,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
