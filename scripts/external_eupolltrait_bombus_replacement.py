#!/usr/bin/env python3
"""Size coverage on the same plant across sites differing in focal Bombus records."""
import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import comb, log2
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from eupolltrait_plant_swap_summary import DRAWS, SEED
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_floral_symmetry import STRICT, flower_source
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download


SIZE = ["all_gap", "mechanical", "offset"]
NEAREST = ["distance_p", "distance_n", "distance_gain", "close_p", "close_n", "close_gain"]
BACKGROUND = ["offset", "background_difference", "adjusted_offset"]
CLOSE_FACTOR = 1.20
TOL = 1e-12


@lru_cache(maxsize=2048)
def minimum_weights(n, k):
    """Probability that sorted position j is the first selected in a uniform k-subset."""
    if not 1 <= k <= n:
        raise ValueError("Rarefaction requires 1 <= k <= n.")
    total = comb(n, k)
    return np.array([comb(n-j-1, k-1)/total for j in range(n-k+1)])


def nearest_profile(target, values, k):
    distances = np.sort(np.abs(np.asarray(values)-target))
    weights = minimum_weights(len(distances), k)
    ranked = distances[:len(weights)]
    return float(weights @ ranked), float(weights @ (ranked <= log2(CLOSE_FACTOR) + TOL))


def background_summary(first, second, plants_p, plants_n, bombus, size_mean):
    if min(len(plants_p), len(plants_n)) < 3:
        return np.nan, None, None
    p = frozenset().union(*(first[x] for x in plants_p))
    n = frozenset().union(*(second[x] for x in plants_n))
    other_p, other_n = p-bombus, n-bombus
    if min(len(other_p), len(other_n)) < 5:
        return np.nan, None, None
    return size_mean(other_n) - size_mean(other_p), bool(p & bombus), bool(n & bombus)


def collect(visits, traits, symmetry, monthly=False):
    period = ["Study_id","year"] + (["month"] if monthly else [])
    fields = period + ["Latitude","Longitude",PLANT,"name"]
    links = visits[fields].dropna().drop_duplicates()
    bombus = frozenset(s for s in traits if s.split()[0] == "bombus")

    @lru_cache(maxsize=48000)
    def size_mean(roster):
        return float(np.mean([traits[s] for s in sorted(roster)]))

    @lru_cache(maxsize=64000)
    def profile(target, roster, k):
        return nearest_profile(traits[target], [traits[s] for s in sorted(roster)], k)

    cols = ["study","year"] + (["month"] if monthly else []) + ["site1","site2","plant"]
    extra = ["symmetry","k","equal_non_bombus_richness","number_p","number_n", *SIZE[1:], *NEAREST,
             "background_difference","background_p","background_n","shared_difference","shared_p","shared_n"]
    records, broad = [], []
    for time, frame in links.groupby(period, sort=True):
        sites = []
        for point, observations in frame.groupby(["Latitude","Longitude"], sort=True):
            rosters = observations.groupby(PLANT).name.agg(frozenset).to_dict()
            if len(rosters) >= 5 and observations.name.nunique() >= 5:
                sites.append((point,rosters))
        for (site1, first),(site2, second) in combinations(sites,2):
            common = first.keys() & second.keys()
            for plant in sorted(common):
                f, s = first[plant], second[plant]
                if bool(f & bombus) == bool(s & bombus):
                    continue
                p, n, net_p, net_n = (f, s, first, second) if f & bombus else (s, f, second, first)
                gap = size_mean(p) - size_mean(n)
                key = (*time, site1, site2, plant)
                broad.append((*key, gap))
                other = p - bombus
                if not other:
                    continue
                targets = sorted(p & bombus)
                k = min(len(other), len(n))
                mechanical = size_mean(p) - size_mean(other)
                offset = size_mean(n) - size_mean(other)
                if abs(gap - (mechanical - offset)) > TOL:
                    raise ValueError("Signed size partition failed.")
                dp, cp = np.mean([profile(v, other, k) for v in targets], axis=0)
                dn, cn = np.mean([profile(v, n, k) for v in targets], axis=0)
                bg = background_summary(net_p, net_n, net_p.keys()-{plant}, net_n.keys()-{plant}, bombus, size_mean)
                common_other = common - {plant}
                bg_shared = background_summary(net_p, net_n, common_other, common_other, bombus, size_mean)
                records.append((*key, gap, symmetry.get(plant), k, len(other)==len(n),
                                len(other), len(n), mechanical, offset, dp, dn, dp-dn, cp, cn, cn-cp, *bg, *bg_shared))
    return (pd.DataFrame.from_records(broad, columns=cols+["all_gap"]),
            pd.DataFrame.from_records(records, columns=cols+["all_gap"]+extra))


def summarize(rows, fields, groups, ratio=False):
    keys = ["study","year","plant"]
    if "month" in rows:
        plants = rows.groupby(keys+["month"])[fields].mean().groupby(level=keys).mean()
    else:
        plants = rows.groupby(keys)[fields].mean()
    studies = plants.groupby(level=["study","year"]).mean().groupby(level="study").mean()
    labels, code = np.unique([groups[s] for s in studies.index], return_inverse=True)
    out = {"plant_site_pairs":len(rows), "plants":int(rows.plant.nunique()),
           "study_year_site_pairs":len(rows[["study","year","site1","site2"]].drop_duplicates()),
           "studies":len(studies), "groups":len(labels), "metrics":{}}
    weights = None
    if len(labels)>=2:
        n = len(labels)
        draws = np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=DRAWS)
        weights = draws[:,code]
    for field in fields:
        v = studies[field].to_numpy()
        metric = {"estimate":float(v.mean()) if len(v) else None, "ci95":None,
                  "positive_studies":int((v>TOL).sum()), "negative_studies":int((v < -TOL).sum()),
                  "delete_group_range":None}
        if weights is not None:
            sim = (weights @ v)/weights.sum(axis=1)
            omitted = [float(v[code!=i].mean()) for i in range(len(labels))]
            metric.update(ci95=np.quantile(sim, [.025,.975]).tolist(), delete_group_range=[min(omitted),max(omitted)])
        out["metrics"][field] = metric
    if ratio:
        record = {"estimate":None, "ci95":None, "positive_denominator_draws":0}
        if len(studies) and studies.mechanical.mean() > TOL:
            record["estimate"] = float(studies.offset.mean()/studies.mechanical.mean())
            if weights is not None:
                denominator = weights @ studies.mechanical.to_numpy()
                record["positive_denominator_draws"] = int((denominator > TOL).sum())
                if (denominator > TOL).all():
                    sim = (weights @ studies.offset.to_numpy())/denominator
                    record["ci95"] = np.quantile(sim,[.025,.975]).tolist()
        out["offset_over_mechanical"] = record
    return out


def panel(visits, traits, symmetry, groups, monthly=False):
    broad, rows = collect(visits, traits, symmetry, monthly)
    results = {"all_discordant":summarize(broad,["all_gap"],groups),
               "excluded_bombus_only_at_recorded_site":len(broad)-len(rows),
               "primary":summarize(rows,SIZE+NEAREST,groups,ratio=True),
               "minimum_richness_one":int(rows.k.eq(1).sum()),
               "two_other_bees_each":summarize(rows.loc[rows.k.ge(2)],SIZE+NEAREST,groups,ratio=True),
               "equal_non_bombus_richness":summarize(rows.loc[rows.equal_non_bombus_richness.eq(True)],SIZE,groups,ratio=True)}
    for state in ["bilateral","radial"]:
        results["strict_"+state] = summarize(rows.loc[rows.symmetry.eq(state)], SIZE, groups, ratio=True)
    for source in ["background","shared"]:
        sub = rows.dropna(subset=[source+"_difference"]).copy()
        sub["background_difference"] = sub[source+"_difference"]
        sub["adjusted_offset"] = sub.offset - sub.background_difference
        out = {"all":summarize(sub,BACKGROUND,groups)}
        both = sub[source+"_p"].eq(True) & sub[source+"_n"].eq(True)
        only_p = sub[source+"_p"].eq(True) & sub[source+"_n"].eq(False)
        out.update(bombus_on_other_flowers_at_both=summarize(sub.loc[both],BACKGROUND,groups),
                   bombus_on_other_flowers_at_recorded_site_only=summarize(sub.loc[only_p],BACKGROUND,groups),
                   two_other_bees_each=summarize(sub.loc[sub.k.ge(2)],BACKGROUND,groups))
        results[source] = out
    return results


def self_test():
    assert np.allclose(minimum_weights(4,2),[.5,1/3,1/6])
    assert np.allclose(nearest_profile(2.,[2.,1.,0.],2),[1/3,2/3])
    assert np.allclose(nearest_profile(1.,[1.+log2(CLOSE_FACTOR),3.],1),[(log2(CLOSE_FACTOR)+2)/2,.5])
    traits = {"bombus one":3., **{"small "+v:1. for v in ["a","b","c","d","e"]}, "large one":2.}
    plants = ["rosa alba","salix alba","third one","fourth one","fifth one","sixth one","last one"]
    records=[]
    for site in [1,2]:
        local = [["bombus one","small a"],["bombus one"]] if site==1 else [["large one"],["small b"]]
        local += [["small "+v] for v in ["a","b","c","d","e"]]
        for plant,roster in zip(plants,local):
            records.extend(("s",1,site,0,plant,bee) for bee in roster)
    df=pd.DataFrame(records+[records[0]],columns=["Study_id","year","Latitude","Longitude",PLANT,"name"])
    p=panel(df,traits,{"rosa alba":"radial"},{"s":"g"})
    assert p["all_discordant"]["plant_site_pairs"] == 2 and p["excluded_bombus_only_at_recorded_site"] == 1
    assert [p["primary"]["metrics"][k]["estimate"] for k in SIZE] == [0.,1.,1.]
    assert p["primary"]["metrics"]["distance_gain"]["estimate"] == 1.
    assert p["shared"]["all"]["metrics"]["adjusted_offset"]["estimate"] == 1.
    assert p["strict_bilateral"]["studies"] == 0 and p["primary"]["offset_over_mechanical"]["estimate"] == 1.
    # Site orientations and observation multiplicities leave estimates unchanged.
    rev=panel(df.assign(Latitude=-df.Latitude),traits,{"rosa alba":"radial"},{"s":"g"})
    assert rev==p


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required")
    taxonomy, measurements, _, bee_pins = load_traits()
    traits, _ = corrected_traits(measurements,"bee")
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        labels, _, flower_pins = flower_source(folder)
        net_pins = {k:download(BASE+k,folder/k,sha,5_000_000,blob) for k,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(folder/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        metadata=pd.read_csv(folder/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    groups,_=components(metadata)
    keys,_=scope(metadata)
    data={"source_pins":{"bee_traits":bee_pins,"flowers":flower_pins,"network":net_pins},
          "bootstrap":{"seed":SEED,"draws":DRAWS},"size_match_factor":CLOSE_FACTOR}
    ids=set()
    for cohort,selection in [("validation",keys),("discovery",None)]:
        net,_=prepare_network(raw,metadata,eligible_study_year=selection)
        assert ids.isdisjoint(net.Study_id)
        ids.update(net.Study_id)
        vis,_=focal_visits(net,traits,taxonomy)
        data[cohort]=panel(vis,traits,labels[STRICT],groups)
        if cohort=="validation":
            data["validation_same_month"]=panel(vis,traits,labels[STRICT],groups,monthly=True)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("FD_EUPOLLTRAIT_BOMBUS_REPLACEMENT_RESULT",json.dumps(data,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
